"""Exact finite checks for a Hardy-space two-endpoint compactness theorem."""
import argparse
import ast
import hashlib
import json
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", errors="strict", newline="\n")


class Bad(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise Bad(label)


def inv(x):
    return F(1, x)


class C:
    def __init__(self, x=0, y=0):
        if isinstance(x, C):
            self.x, self.y = x.x, x.y
        else:
            self.x, self.y = F(x), F(y)

    def __add__(self, other):
        v = C(other)
        return C(self.x + v.x, self.y + v.y)

    __radd__ = __add__

    def __neg__(self):
        return C(-self.x, -self.y)

    def __sub__(self, other):
        return self + (-C(other))

    def __rsub__(self, other):
        return C(other) - self

    def __mul__(self, other):
        v = C(other)
        return C(self.x * v.x - self.y * v.y, self.x * v.y + self.y * v.x)

    __rmul__ = __mul__

    def cb(self):
        return C(self.x, -self.y)

    def n2(self):
        return self.x ** 2 + self.y ** 2

    def iv(self):
        return self.cb() * inv(self.n2())

    def __eq__(self, other):
        v = C(other)
        return self.x == v.x and self.y == v.y


def kernel(z, p, q, u, v):
    b = 1 - z.n2()  # m01
    A = 1 - z.cb() * p  # m02
    B = 1 - z.cb() * q  # m03
    a, c = A.iv(), B.iv()
    x = u * a - v * c  # m04
    y = b * (u * p * a * a - v * q * c * c)  # m05
    U = y - b * q * c * x  # m06
    V = y - b * p * a * x  # m07
    Q = b * a * x - z.cb() * U  # m08
    return b, A, B, x, y, U, V, Q


def kernel_checks():
    zz = [C(), C(F(3, 8), F(-1, 5)), C(F(-7, 11), F(1, 8)), C(F(63, 64))]
    zs = [C(), C(F(5, 8), F(1, 7)), C(F(-3, 7), F(2, 3)), C(F(255, 256))]
    uv = [(C(1), C(1)), (C(2, -1), C(-2, 1)), (C(-1, 2), C(3, -2)), (C(), C(5))]
    n = 0
    for z in zz:
        for p in zs:
            for q in zs:
                for u, v in uv:
                    b, A, B, x, y, U, V, Q = kernel(z, p, q, u, v)
                    ck(b == 1 - z.x * z.x - z.y * z.y, "normalization")
                    ck(A == C(1 - z.x * p.x - z.y * p.y, z.y * p.x - z.x * p.y), "A")
                    ck(B == C(1 - z.x * q.x - z.y * q.y, z.y * q.x - z.x * q.y), "B")
                    ck(x * A * B == u * B - v * A, "kernel row")
                    ck(y * A * A * B * B == b * (u * p * B * B - v * q * A * A), "derivative row")
                    ck(U * A * A * B == b * u * (p - q), "eliminate first")
                    ck(V * A * B * B == b * v * (p - q), "eliminate second")
                    ck(Q * A * B == b * (u - v), "weight discrepancy")
                    ck(b * b <= 4 * min(A.n2(), B.n2()), "bounded multiplier")
                    check_p = b * (U.n2() + V.n2())
                    scale = b ** 3 * (p - q).n2() * inv(A.n2() * B.n2())
                    ck(check_p == scale * (u.n2() * inv(A.n2()) + v.n2() * inv(B.n2())), "P")
                    ck(b * Q.n2() == b ** 3 * (u - v).n2() * inv(A.n2() * B.n2()), "Q")
                    n += 1
    for t in (F(0), F(1, 4), F(19, 20)):
        # Tail formula obtained by differentiating a geometric polynomial twice.
        for m in range(1, 16):
            tail = t ** m * ((m + 1) ** 2 + (1 - 2 * m * m - 2 * m) * t + m * m * t * t)
            b = 1 - t
            ck(b ** 3 * sum(i * i * t ** (i - 1) for i in range(1, m + 1)) + tail == 1 + t, "norm ell")
    return n


def geoterms(h, d, g, cp):
    # |A|<=cp*h, |B|<=cp*h+d and b>=h yield these rational lower bounds.
    sep = d * inv(cp * h + d)  # m09
    trunc = g * inv(cp + g)  # m10
    pu = inv(cp ** 4 * h) * sep ** 2  # m11
    qu = inv(cp ** 4 * h)  # m12
    return sep, trunc, pu, qu


def geochecks():
    n = 0
    units = [C(1), C(F(3, 5), F(4, 5)), C(F(-5, 13), F(12, 13))]
    for k in range(1, 8):
        h = F(1, 2 ** k)
        for a in units:
            z = (1 - h) * a
            for m in (1, 2, 4, 16, 67):
                t = h * F(3, 4)
                p = (1 - t) * a
                q = (1 - t * inv(m)) * a
                d = t * (1 - inv(m))
                x, y = (1 - z.cb() * p).n2(), (1 - z.cb() * q).n2()
                b = 1 - z.n2()
                for g in (F(1, 66), F(1, 7), F(1, 4)):
                    cp = 6
                    sep, trunc, pu, qu = geoterms(h, d, g, cp)
                    ck(d == sep * (cp * h + d), "window separation")
                    ck(g == trunc * (cp + g), "threshold")
                    ck(pu * cp ** 4 * h * (cp * h + d) ** 2 == d ** 2, "P power")
                    ck(qu * cp ** 4 * h == 1, "Q power")
                    if d >= g * h:
                        ck(sep >= trunc and d ** 2 * b ** 3 >= pu * x * x * y, "window bound")
                    ck(b ** 3 >= qu * x * y, "common window")
                    n += 1
    # Near/far radial tests with perfect-square distances, including coincident p=q.
    for p in [F(0), F(1, 7), F(63, 64), F(511, 512)]:
        for q in [F(0), F(5, 11), F(61, 64), F(510, 512)]:
            d = abs(p - q)
            rho = d * inv(1 - p * q)  # m13
            ck(rho * (1 - p * q) == abs(q - p), "rho")
            if 16 * rho < 1:
                ck(15 * d <= 2 * min(1 - p, 1 - q), "near segment")
            else:
                ck(max(1 - p, 1 - q) <= 16 * d, "far depths")
    return n


def choose(p, q, tp, tq):
    # Circle of normalized circumference one, angles and depths rational.
    gap = min(abs(p - q), 1 - abs(p - q))  # m14
    B = max(4 * gap, 2 * tp, 2 * tq)  # m15
    h = F(1)
    while h * F(1, 2) >= B:
        h *= F(1, 2)
    for a in (F(0), F(1, 3), F(2, 3)):
        i = int(((p - a) % 1) * inv(h))
        j = int(((q - a) % 1) * inv(h))
        if i == j:
            return gap, B, h, a, i
    raise Bad("missing adjacent grid")


def gridchecks():
    n = 0
    for den in (12, 25, 64):
        for k in range(den):
            for off in (0, 1, 2, -1, den // 2):
                p, q = F(k, den), F((k + off) % den, den)
                for tp, tq in ((F(1, 64), F(1, 128)), (F(1, 2), F(1)), (F(1, 8), F(1, 16))):
                    gap, B, h, a, i = choose(p, q, tp, tq)
                    ck(gap == min((p-q) % 1, (q-p) % 1), "short arc")
                    ck(B == max(2 * tp, 2 * tq, 4 * gap), "ancestor scale")
                    ck(h <= min(1, 2 * B) and h >= min(1, B), "dyadic bracket")
                    ck(h >= max(tp, tq), "contains depths")
                    ck(all(i * h <= (y - a) % 1 < (i+1) * h for y in (p, q)), "contains angles")
                    deltalow = max(gap * F(4, 33), tp * F(1, 16), tq * F(1, 16))
                    ck(h <= 66 * deltalow, "66 bound")
                    n += 1
    return n

def averages(leaves):
    m = len(leaves)
    a = {m+i: C(x) for i, x in enumerate(leaves)}
    for i in range(m - 1, 0, -1):
        a[i] = (a[2 * i] + a[2 * i + 1]) * F(1, 2)  # m16
    return a


def length(i):
    return F(1, 2 ** (i.bit_length() - 1))  # m17


def stops(a, eta):
    prev = {1: 1}
    last = {1: 1}
    jumps = {}
    for i in range(2, len(a) + 1):
        s = last[i // 2]
        delta = a[i] - a[s]  # m18
        if delta.n2() > eta ** 2 * a[s].n2():  # m19
            prev[i] = s
            last[i] = i
            jumps[i] = delta
        else:
            last[i] = s
    return prev, last, jumps


def treechecks():
    count = 0
    for m in [8, 16, 32]:
        fixtures = [
            [C((i * 113 + 71) % 29 - 14, (i * i - 7) % 13) for i in range(m)],
            [C(1 if i % 2 else -1) for i in range(m)],
            [C(2 ** (i % 3), 1 - (i % 4)) for i in range(m)],
            [C(F(10) + F(i % 5, 6)) for i in range(m)],
        ]
        for leaves in fixtures:
            a = averages(leaves)
            norm = sum(v.n2() for v in leaves) * inv(m)
            for node in a:
                h = length(node)
                ck(h * 2 ** (node.bit_length() - 1) == 1, "level weights")
                num = int(h * m)
                k = (node - int(inv(h))) * num
                ck(a[node] * num == sum(leaves[k:k+num], C()), "averaging")
            for eta in (F(1, 10), F(1, 4), F(2, 5)):
                prev, last, jumps = stops(a, eta)
                eng = sum(length(i) * x.n2() for i, x in jumps.items())  # m20
                ck(eng == sum((a[i]-a[prev[i]]).n2() * length(i) for i in jumps), "stop energy")
                ck(eng <= norm - a[1].n2(), "orthogonal projection")
                weights = []
                for i in a:
                    j = i
                    while j:
                        w = F((i * 3 + j * 7) % 5 + 1, m * (1+i))
                        weights.append((i, j, w))
                        sj, si = last[j], last[i]
                        jump2 = (a[i] - a[sj]).n2()
                        if sj == si:
                            ck(jump2 <= eta ** 2 * a[sj].n2(), "common stopping value")
                            ck((a[i]-a[j]).n2() <= (2*eta*inv(1-eta))**2 * a[i].n2(), "same stop")
                        else:
                            t = si
                            while prev[t] != sj:
                                t = prev[t]
                            for l in (si, t):
                                ck(below(i, l) and below(l, j) and l != j, "truncated charge")
                                ck(jumps[l] == a[l] - a[prev[l]], "jump sign")
                                ck(jumps[l].n2() > eta ** 2 * a[prev[l]].n2(), "first crossing")
                            ck(a[j].n2() <= ((1+eta)*inv(eta))**2 * jumps[t].n2(), "first charge")
                            ck(a[i].n2() <= ((1+eta)*(1+inv(eta)))**2 * jumps[si].n2(), "last charge")
                        count += 1
                        j //= 2
                test_tree_form(a, weights, eta, jumps, last, prev, norm)
    return count


def below(a, b):
    while a > b:
        a //= 2
    return a == b


def test_tree_form(a, weights, eta, jumps, last, prev, norm):
    window = {}
    marginal = {}
    for k in a:
        window[k] = sum(w for i,j,w in weights if below(i,k) and below(k,j))  # m21
        marginal[k] = sum(w for i,j,w in weights if below(i,k))  # m22
        ck(window[k] == sum(w for i,j,w in weights if k in chain(i,j)), "full truncated window")
        ck(marginal[k] == sum(w for i,j,w in weights if k in chain(i,1)), "full marginal window")
    M = max(t * inv(length(k)) for k,t in marginal.items())  # m23
    ck(all(t <= length(k)*M for k,t in marginal.items()), "marginal Carleson quotient")
    ck(any(t == length(k)*M for k,t in marginal.items()), "marginal sharp ratio")
    embed = sum(w*a[i].n2() for i,j,w in weights)
    ck(embed <= 4*M*norm, "dyadic maximal embedding")
    charge = sum(window[k]*d.n2() for k,d in jumps.items())
    same = sum(w*(a[i]-a[j]).n2() for i,j,w in weights if last[i] == last[j])
    diff = sum(w*(a[i]-a[j]).n2() for i,j,w in weights if last[i] != last[j])
    ck(same <= (2*eta*inv(1-eta))**2 * embed, "same term budget")
    large = (1+eta)*(1+inv(eta))
    ck(diff <= 4*large**2*charge, "between-endpoint budget")


def chain(i, j):
    nodes = [i]
    while nodes[-1] != j:
        nodes.append(nodes[-1] // 2)
    return nodes


def alias_classes(M, N, co):
    # Midpoint Fourier samples: n and n+M have opposite phases.
    c = [F(0) for j in range(M)]
    for n in range(N, 2*N):
        c[n % M] += (-1) ** (n // M) * co[n-N]  # m24
    return c


def freqchecks():
    count = 0
    for j in range(7):
        N = 2 ** j
        co = [F((i*17+11) % 23 - 9, (i%4)+1) for i in range(N)]
        for k in range(7):
            M = 2 ** k
            cc = alias_classes(M, N, co)
            h = inv(M)
            raw = sum(c*c for c in cc)
            alt = sum(
                (-1 if ((n-t)//M) % 2 else 1)*co[n-N]*co[t-N] for n in range(N,2*N) for t in range(N,2*N)
                if (n-t) % M == 0
            )
            ck(raw == alt, "Fourier midpoint alias form")
            cap = 1 + N*h  # m25
            ck(cap - 1 == F(N,M), "alias group cap")
            ck(raw <= cap*sum(v*v for v in co), "alias operator norm")
            for n in range(N,2*N):
                radius = 1 - h * F(1, 2)  # m26
                ck(2 * (1-radius) * M == 1, "Whitney midpoint")
                radial = radius ** n  # m27
                ck(radial == F((2*M-1)**n,(2*M)**n), "Taylor midpoint")
                ck(1-radial <= F(n,2*M), "Bernoulli small band")
                # (1+x)^n >= 1+nx and 1-x <= 1/(1+x).
                ck(radial * (1 + n*h*F(1,2)) <= 1, "reciprocal high band")
                count += 1
    # Exact summable rational envelopes: high tail at j=2i or 2i+1 <= 2^(-i).
    for K in [1,2,7,15]:
        a = sum(F(1,2**j) for j in range(1,K+1))
        b = sum(F(1,2**(j//2)) for j in range(0,2*K))
        ck(a == 1-F(1,2**K) and b == 4*a, "two-sided row sum")
    return count


def mulpoly(a, b):
    c = [F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y  # m28
    return c


def evalp(a, t):
    x = F()
    for y in reversed(a):
        x = x*t+y  # m29
    return x


def bergman(alpha, n):
    b = F(1)
    for j in range(1,n+1):
        b *= F(j) * inv(j+1+alpha)  # m30
    return b


def lp(n):
    return F(n,n+1) if n else F()  # m31


def block(u,p,v,q,cols,alpha):
    A, B = [F(1)], [F(1)]
    rows = []
    for n in range(cols):
        a = mulpoly(u,A)
        b = mulpoly(v,B)
        H = [F()]*max(len(a),len(b))
        for j,c in enumerate(a):
            H[j] += c
        for j,c in enumerate(b):
            H[j] -= c  # m32
        rows.append(H)
        A = mulpoly(A,p)
        B = mulpoly(B,q)
    def inner(x,y):
        return sum(a*b*bergman(alpha,i) for i,(a,b) in enumerate(zip(x,y)))  # m33
    return rows, [[inner(x,y) for y in rows] for x in rows]


def quadratic(G,x):
    return sum(a*b*G[i][j] for i,a in enumerate(x) for j,b in enumerate(x))  # m34


def psd(G):
    # Rational Schur complement. A zero diagonal in a PSD matrix forces a zero row.
    T = [u[:] for u in G]
    while T:
        piv = T[0][0]
        if piv < 0:
            return False
        if not piv:
            if any(T[0][1:]):
                return False
            T = [u[1:] for u in T[1:]]
            continue
        T = [[T[i][j] - T[i][0]*T[0][j]*inv(piv) for j in range(1,len(T))]
             for i in range(1,len(T))]
    return True


def matchecks():
    count = 0
    for n in range(1,14):
        ck(bergman(0,n) == inv(n+1), "area moment")
        ck(bergman(1,n) == F(2,(n+1)*(n+2)), "first weight moment")
        ck(lp(n) == n*n*(F(1,n)-F(1,n+1)), "Dirichlet moment")
    for alpha in (F(-1,2),F(0),F(1),F(2)):
        for p,q in (([F(1,5),F(2,5)],[F(1,9),F(-2,3)]),([F(0),F(1,2)],[F(0),F(1,2)])):
            for u,v in (([F(2),F(-3)],[F(2),F(-3)]),([F(1),F(3)],[F(-1),F(2)])):
                cols = 5
                rows,G = block(u,p,v,q,cols,alpha)
                for t in (F(0),F(1,7),F(-3,8)):
                    for n,h in enumerate(rows):
                        ref = sum(c*t**i for i,c in enumerate(u))*sum(c*t**i for i,c in enumerate(p))**n
                        ref -= sum(c*t**i for i,c in enumerate(v))*sum(c*t**i for i,c in enumerate(q))**n
                        ck(evalp(h,t) == ref, "analytic polynomial action")
                        count += 1
                tr = sum(G[i][i] for i in range(cols))  # m35
                for i in range(cols):
                    ck(G[i][i] == sum(vv*vv*bergman(alpha,j) for j,vv in enumerate(rows[i])), "Gram diag")
                ck(psd(G), "Gram positivity")
                ck(tr == sum(sum(vv*vv*bergman(alpha,j) for j,vv in enumerate(r)) for r in rows), "trace")
                cap = [[(tr if i==j else 0)-G[i][j] for j in range(cols)] for i in range(cols)]  # m36
                ck(psd(cap), "trace operator bound")
                for x in ([F(1)]*cols,[F(1),F(-2),F(3),F(-4),F(5)]):
                    coeff = [sum(a*r[j] for a,r in zip(x,rows) if j<len(r)) for j in range(max(map(len,rows)))]
                    y2 = sum(vv*vv*bergman(alpha,j) for j,vv in enumerate(coeff))
                    ck(quadratic(G,x) == y2, "matrix vs independent expansion")
                    ck(quadratic(cap,x) == tr*sum(t*t for t in x)-y2, "dual bound slack")
    return count



def obstruction_checks():
    # Per-cell ratio tends to zero, whereas the normalized complete-window mass equals one.
    count = 0
    for n in range(1, 11):
        h = F(1, 2 ** n)
        scales = []
        for k in range(1, n + 1):
            size = h * F(1, 2 ** k)
            atom = size * F(1, n)
            scales.append((2 ** k) * atom)
            ck(atom * n == size, "single box density")
            count += 1
        ck(sum(scales) == h, "whole-window obstruction")
    # Rational lower-bound rectangle for alpha=1, p=q=w, u=(1-w)^(-1), v=-u.
    # At depth t in [h/2,h] and angular displacement <=h/4: |1-w|<=5h/4.
    # With z=1-h: |A|<=9h/4, b>=h, 1-|w|^2>=h/2; all constants are rational.
    for k in range(2, 12):
        h = F(1, 2**k)
        u2 = inv((F(5,4)*h)**2)
        radius = 1-h
        # Area lower bound h^2/(8*pi) >= h^2/32; also dnu=2(1-|w|^2)dA.
        area = h*h*F(1,32)
        mass = area*h*u2
        lower = 4 * mass * h**3 * inv((F(9,4)*h)**4)
        ck(mass == F(1,50)*h and radius >= F(3,4), "Carleson test rectangle")
        ck(lower == F(512,164025), "opposite-phase lower bound")
        count += 1
    return count

# Edits target mathematical implementation lines, not check predicates or expected answers.
EDITS = [
    ("1 - z.n2()", "1 + z.n2()", "kernel"),
    ("z.cb() * p", "z * p", "kernel"),
    ("z.cb() * q", "z * q", "kernel"),
    ("u * a - v * c", "u * a + v * c", "kernel"),
    ("v * q * c * c", "v * q * c", "kernel"),
    ("b * q * c * x", "b * p * c * x", "kernel"),
    ("b * p * a * x", "b * q * a * x", "kernel"),
    ("- z.cb() * U", "+ z.cb() * U", "kernel"),
    ("cp * h + d", "cp * h + 2 * d", "geo"),
    ("cp + g", "cp + 2 * g", "geo"),
    ("cp ** 4", "cp ** 3", "geo"),
    ("cp ** 4", "cp ** 5", "geo"),
    ("1 - p * q", "1 + p * q", "geo"),
    ("min(abs", "max(abs", "grid"),
    ("4 * gap", "3 * gap", "grid"),
    ("F(1, 2)", "F(1, 3)", "tree"),
    ("F(1, 2 **", "F(2, 2 **", "tree"),
    ("a[i] - a[s]", "a[s] - a[i]", "tree"),
    ("eta ** 2", "eta ** 4", "tree"),
    ("length(i) * x.n2()", "x.n2()", "tree"),
    ("below(k,j)", "below(j,k)", "tree"),
    ("below(i,k)", "below(k,i)", "tree"),
    ("t * inv(length(k))", "t * length(k)", "tree"),
    ("(-1) ** (n // M)", "1", "freq"),
    ("1 + N*h", "2 + N*h", "freq"),
    ("F(1, 2)", "F(1, 3)", "freq"),
    ("radius ** n", "radius ** (n+1)", "freq"),
    ("c[i+j] += x*y", "c[i+j] -= x*y", "matrix"),
    ("x*t+y", "x*t-y", "matrix"),
    ("j+1+alpha", "j+2+alpha", "matrix"),
    ("F(n,n+1)", "F(n,n+2)", "matrix"),
    ("H[j] -= c", "H[j] += c", "matrix"),
    ("bergman(alpha,i)", "bergman(alpha,i+1)", "matrix"),
    ("a*b*G[i][j]", "a*b*G[i][i]", "matrix"),
    ("G[i][i] for", "2*G[i][i] for", "matrix"),
    ("else 0)-G[i][j]", "else 0)+G[i][j]", "matrix"),
]

GROUPS = dict(kernel=kernel_checks, geo=geochecks, grid=gridchecks, tree=treechecks, freq=freqchecks,
              matrix=matchecks, obstruction=obstruction_checks)


def layout(src):
    buf = src.encode("ascii")
    ck(b"\r" not in buf and buf.endswith(b"\n"), "LF")
    ck(not buf.startswith(b"#!") and max(map(len,src.splitlines())) <= 115, "layout")
    root = ast.parse(src)
    ck(not any(type(x).__name__ in ("D"+"iv","As"+"sert") for x in ast.walk(root)), "forbidden syntax")
    ck(not any(isinstance(x,ast.Constant) and type(x.value).__name__ == "fl"+"oat" for x in ast.walk(root)),
       "nonrational literal")
    ck(not any(isinstance(x,ast.Attribute) and x.attr in ("write_"+"text","bit_"+"count") for x in ast.walk(root)),
       "invalid method")


def mutate(src):
    lines = src.splitlines(keepends=True)
    seen = set()
    reasons = []
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp, "probe.py")
        for ix, (old,new,group) in enumerate(EDITS,1):
            tag = "# m%02d" % ix
            ids = [i for i,l in enumerate(lines) if l.rstrip().endswith(tag)]
            ck(len(ids) == 1 and ids[0] not in seen, "unique edit line")
            idx = ids[0]
            seen.add(idx)
            ck(lines[idx].count(old) == 1, "unique replacement")
            clone = lines[:]
            clone[idx] = clone[idx].replace(old,new)
            ck(sum(a != b for a,b in zip(lines,clone)) == 1, "physical line count")
            p.write_bytes("".join(clone).encode("ascii"))
            ans = []
            for flags in (["-B","-S"],["-B","-S","-O"]):
                r = subprocess.run([sys.executable]+flags+[str(p),"--probe",group],capture_output=True)
                if r.stderr or r.returncode != 7 or not r.stdout.startswith(b"FAIL: "):
                    raise Bad("mutant %02d not killed cleanly: %r %r" % (ix,r.stdout[:100],r.stderr[:100]))
                ans.append(r.stdout)
            ck(ans[0] == ans[1], "dual mutation observation")
            reasons.append("%02d:%s" % (ix,ans[0].decode().strip()))
    return {"physical_mutants":len(seen),"modes_per_mutant":2,"killed":reasons}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mutate",action="store_true")
    ap.add_argument("--probe",choices=sorted(GROUPS))
    args = ap.parse_args()
    if args.probe:
        GROUPS[args.probe]()
        print("PASS")
        return
    raw = Path(__file__).read_bytes()
    src = raw.decode("ascii")
    layout(src)
    out = {"checks":{k:f() for k,f in GROUPS.items()},
           "scope":"exact finite audits; analytic limits are proved in the paper"}
    if args.mutate:
        out.update(mutate(src))
    print(json.dumps(out,ensure_ascii=True,sort_keys=True,separators=(",",":")))


if __name__ == "__main__":
    try:
        main()
    except Bad as err:
        print("FAIL: " + str(err))
        sys.exit(7)
