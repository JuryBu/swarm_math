"""Exact tests for Virasoro coinvariant osculating flags; standard library only."""
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(truth, label):
    if not truth:
        raise ValueError(label)


def weight(k, a):
    return Q(-(2*k-a)*(a-1), 2*(2*k+1))


def charge(k):
    return Q(-2*(k-1)*(6*k-1), 2*k+1)


def canon(k, a):
    return min(a, 2*k+1-a)


@lru_cache(None)
def fusion(k, a, b):
    stop = min(a+b, 4*k+2-a-b)
    return frozenset(canon(k, t) for t in range(abs(a-b)+1, stop, 2))


def sector(k, a, b, c, d):
    return sorted(fusion(k, a, b) & fusion(k, c, d))


def torus(k, a):
    return [j for j in range(1, k+1) if canon(k, a) in fusion(k, j, j)]


def determinant(mat):
    a = [list(map(Q, row)) for row in mat]
    ans = Q(1)
    for i in range(len(a)):
        j = next((j for j in range(i, len(a)) if a[j][i]), None)
        if j is None:
            return Q(0)
        if j != i:
            a[i], a[j] = a[j], a[i]
            ans = -ans
        d = a[i][i]
        ans *= d
        for j in range(i+1, len(a)):
            z = a[j][i] * Q(1, d)
            for p in range(i+1, len(a)):
                a[j][p] -= z*a[i][p]
    return ans


def vdm(xs):
    return math.prod(xs[j]-xs[i] for j in range(len(xs)) for i in range(j))


def falling(x, i):
    return math.prod(x-j for j in range(i))


def serre(x, w, i):
    return math.prod(x-Q(w+2*j, 12) for j in range(i))


def mlde(k, a):
    exps = [weight(k, j)-charge(k)*Q(1, 24) for j in torus(k, a)]
    w = weight(k, a)
    n = len(exps)
    mat = [[serre(x, w, i) for i in range(n)] for x in exps]
    det = determinant(mat)
    need(det == vdm(exps) and det != 0, "Serre Vandermonde")
    rhs = [-serre(x, w, n) for x in exps]
    coeff = [determinant([row[:i]+[t]+row[i+1:] for row, t in zip(mat, rhs)])*Q(1, det) for i in range(n)]
    need(coeff[-1] == 0, "weight two coefficient")
    return coeff


def fs(k, a, b, c, d):
    x, y, z = sector(k, a, b, c, d), sector(k, a, c, b, d), sector(k, a, d, b, c)
    n = len(x)
    need(len(y) == len(z) == n, "crossing rank")
    deg = n*sum(weight(k, v) for v in [a, b, c, d])-sum(weight(k, v) for v in x+y+z)
    need(deg == -Q(n*(n-1), 2), "sphere determinant")
    return n


def hzero(m):
    return sum(1 for b in range(m//6+1) if (m-6*b) % 4 == 0)


def hone(m):
    return hzero(-10-m)


def compositions(n):
    if not n:
        yield ()
    for i in range(1, n+1):
        for rest in compositions(n-i):
            yield (i,)+rest


def bsa(n, t, comp):
    den, u = 1, 0
    for m in comp[:-1]:
        u += m
        den *= u*(n-u)
    return Q(math.factorial(n-1)**2, den)*(-t)**(n-len(comp))


def indicial(k, n, h0, x):
    t = Q(2, 2*k+1)
    ans = Q(0)
    for parts in compositions(n):
        z, l = Q(1), 0
        for m in reversed(parts):
            z *= x-l if m == 1 else (-1)**m*((m-1)*h0-(x-l))
            l += m
        ans += z*bsa(n, t, parts)
    return ans


def add(x, y):
    return [a+b for a, b in zip(x, y)]


def scale(x, a):
    return [v*a for v in x]


def mul(x, y):
    return [sum(x[j]*y[i-j] for j in range(i+1)) for i in range(len(x))]


def deriv(x):
    return [(j+1)*x[j+1] for j in range(len(x)-1)]+[Q(0)]


def binom(a, j):
    return Q(falling(a, j), math.factorial(j))


def power_at(origin, n, m):
    return [binom(n, j)*(-1)**j*origin**(n-j) for j in range(m)]


def nullrow(k, n, at, hs):
    # Coefficients of the ordinary scalar operator acting on the i-th Taylor basis.
    h, h0, h1, hi = hs
    count = n+2
    z = [at, Q(1)]+[Q(0)]*(count-2)
    zm = z[:]
    zm[0] -= 1

    def act(g, m, level):
        gp = deriv(g)
        if m == 1:
            return gp
        hg = scale(g, h+level+h0+h1-hi)
        partials = [add(mul(zm, gp), hg), scale(add(mul(z, gp), hg), -1)]
        acc = [Q(0)]*count
        for pos, wt, part in zip([0, 1], [h0, h1], partials):
            acc = add(acc, scale(mul(g, power_at(pos-at, -m, count)), (m-1)*wt))
            acc = add(acc, scale(mul(part, power_at(pos-at, 1-m, count)), -1))
        return acc

    row = []
    for i in range(n+1):
        val = Q(0)
        for parts in compositions(n):
            g = [Q(0)]*count
            g[i] = Q(1, math.factorial(i))
            level = 0
            for m in reversed(parts):
                g = act(g, m, level)
                level += m
            val += bsa(n, Q(2, 2*k+1), parts)*g[0]
        row.append(val)
    return row


def check():
    cases = 0
    for k in range(2, 9):
        for j in range(1, 2*k+1):
            h = weight(k, j)
            need(h == Q((2*k+1-2*j)**2-(2*k-1)**2, 8*(2*k+1)), "Kac weight")
            need(h == weight(k, canon(k, j)), "identification")
        for a, b, c, d in itertools.combinations_with_replacement(range(1, k+1), 4):
            fs(k, a, b, c, d)
            cases += 1
        for idx in range(k):
            a = 2*idx+1
            js = torus(k, a)
            n = len(js)
            need(js == list(range(idx+1, k+1)), "torus channels")
            h = weight(k, a)
            c = charge(k)
            d = n*(c*Q(1, 2)+h)-12*sum(weight(k, j) for j in js)
            need(d == -n*(n-1), "Hodge coefficient")
            xs = [weight(k, j)-c*Q(1, 24) for j in js]
            need(sum(xs) == Q(n, 12)*(h+n-1), "cusp weight")
            for p in range(n):
                need(hone(2*(n-p)) == 0, "flag extension")
            need(determinant([[falling(x, i) for i in range(n)] for x in xs]) == vdm(xs), "Frobenius")
        need(fs(k, k, k, k, k) == k, "maximal rank")
    for m in range(-45, 46):
        expected = sum(4*a+6*b == m for a in range(12) for b in range(9))
        dual = sum(-4*(a+1)-6*(b+1) == m for a in range(12) for b in range(9))
        need(hzero(m) == expected and hone(m) == dual, "weighted Cech")
        need(max(0, -m-1) == sum(1 for i in range(m+1, 0)), "sphere Cech")
    need([hone(-2*i) for i in range(5, 10)] == [1, 0, 1, 1, 1], "reverse extension gaps")
    for k in range(2, 8):
        h = weight(k, k)
        xs = [weight(k, j)-2*h for j in sector(k, k, k, k, k)]
        for x in xs+[Q(1), Q(2)]:
            need(indicial(k, k, h, x) == math.prod(x-y for y in xs), "BPZ indicial")
    samples = []
    for k, at in [(3, Q(1, 3)), (4, Q(1, 2)), (4, Q(1, 3))]:
        samples.append(nullrow(k, k, at, [weight(k, k)]*4))
    return cases, samples, [mlde(3, 1), mlde(4, 3), mlde(4, 1)]


def five_point(k, labels):
    ids = set(range(5))
    ws = [weight(k, a) for a in labels]
    pairs = list(itertools.combinations(range(5), 2))
    edge = {}
    for pair in pairs:
        rest = sorted(ids-set(pair))
        a, b = [labels[i] for i in pair]
        edge[pair] = {j: len(sector(k, j, *(labels[i] for i in rest))) for j in fusion(k, a, b)}
    rank = sum(edge[pairs[0]].values())
    need(all(sum(row.values()) == rank for row in edge.values()), "five-point fusion crossing")
    psi_sq = sum(ws[i]*ws[j]*(1 if i == j else 2) for i in ids for j in ids)
    ch = rank*psi_sq*Q(1, 2)
    divsq = rank**2*psi_sq
    coeff = {}
    for p, row in edge.items():
        tail = sum(ws[i] for i in ids-set(p))
        coeff[p] = sum(m*weight(k, j) for j, m in row.items())
        ch -= sum(m*(weight(k, j)*tail + weight(k, j)**2*Q(1, 2)) for j, m in row.items())
        divsq -= 2*rank*coeff[p]*tail + coeff[p]**2
    for p, q in itertools.combinations(pairs, 2):
        if set(p) & set(q):
            continue
        single = (ids-set(p)-set(q)).pop()
        divsq += 2*coeff[p]*coeff[q]
        for j, ell in itertools.product(edge[p], edge[q]):
            if labels[single] in fusion(k, j, ell):
                ch += weight(k, j)*weight(k, ell)
    return rank, divsq, ch, divsq*Q(1, 2)-ch


def variable_frames():
    # Operator coefficients are polynomials in a coordinate, represented by Taylor arrays.
    d = 12
    zero = [Q(0)]*d
    u = zero[:]
    u[:3] = [Q(2), Q(-1), Q(3)]
    b = zero[:]
    b[:2] = [Q(5), Q(4)]
    vec = [zero[:]]
    vec[0][0] = 1
    for i in range(9):
        expect = zero[:]
        expect[0] = 1
        for j in range(i):
            expect = mul(u, expect)
        need(vec[-1][:4] == expect[:4], "transition symbol")
        nxt = [zero[:] for _ in range(len(vec)+1)]
        for j, v in enumerate(vec):
            nxt[j] = add(nxt[j], add(mul(u, deriv(v)), mul(b, v)))
            nxt[j+1] = add(nxt[j+1], mul(u, v))
        vec = nxt


def run():
    for k in range(3, 12):
        need(five_point(k, (2, 2, 2, 2, 3)) == (3, 5, Q(1, 2), 2), "five-point Chern number")
    cases, rows, forms = check()
    need(cases == 791, "enumeration coverage")
    need(rows == [
        [Q(-2187, 343), Q(153, 49), Q(12, 7), 1],
        [Q(14336, 243), 0, Q(16, 9), 0, 1],
        [Q(231, 2), Q(-64, 3), 4, Q(10, 3), 1],
    ], "ordinary Fuchsian companion")
    need(forms == [
        [Q(85, 74088), Q(-5, 252), 0],
        [Q(-133, 157464), Q(-1, 972), 0],
        [Q(-253, 559872), Q(53, 5832), Q(-13, 216), 0],
    ], "modular companion")
    need(sector(3, 3, 3, 3, 3) == [1, 2, 3], "sphere channels")
    need([weight(3, j)-2*weight(3, 3) for j in [1, 2, 3]] == [Q(6, 7), Q(4, 7), Q(3, 7)], "sphere exponents")
    need(indicial(2, 2, weight(2, 2), Q(0)) != 0, "zero not an indicial root")
    need(determinant([[0, 1], [2, 3]]) == -2, "row permutation")
    need(fusion(3, 5, 5) == frozenset([1, 3]), "fusion truncation")
    variable_frames()
    return "PASS: 791 sphere tuples; 35 torus labels; BPZ, MLDE, cohomology and logarithmic frames."


# PHYSICAL MUTATIONS
MUTATIONS = [
    ("-(2*k-a)*(a-1)", "-(2*k+a)*(a-1)"),
    ("-2*(k-1)*(6*k-1)", "-2*(k-1)*(6*k+1)"),
    ("min(a, 2*k+1-a)", "min(a, 2*k+2-a)"),
    ("4*k+2-a-b", "4*k-a-b"),
    ("abs(a-b)+1", "abs(a-b)+2"),
    ("stop, 2)", "stop, 1)"),
    ("fusion(k, a, b) &", "fusion(k, a, b) |"),
    ("canon(k, a) in fusion", "a in fusion"),
    ("ans = -ans", "ans = ans"),
    ("ans *= d", "ans += d"),
    ("x-j for j in range(i)", "x+j for j in range(i)"),
    ("Q(w+2*j, 12)", "Q(w+j, 12)"),
    ("weight(k, j)-charge(k)*Q(1, 24)", "weight(k, j)+charge(k)*Q(1, 24)"),
    ("-sum(weight(k, v) for v in x+y+z)", "+sum(weight(k, v) for v in x+y+z)"),
    ("(m-6*b) % 4", "(m-4*b) % 4"),
    ("hzero(-10-m)", "hzero(-12-m)"),
    ("den *= u*(n-u)", "den *= u*(n+u)"),
    ("(-t)**(n-len(comp))", "t**(n-len(comp))"),
    ("(m-1)*h0-(x-l)", "(m-1)*h0+(x-l)"),
    ("h+level+h0+h1-hi", "h+h0+h1-hi"),
    ("g[i] = Q(1, math.factorial(i))", "g[i] = Q(1)"),
    ("(m-1)*wt))", "(m+1)*wt))"),
    ("level += m", "level += 0"),
    ("2*rank*coeff[p]*tail + coeff[p]**2", "2*rank*coeff[p]*tail - coeff[p]**2"),
    ("ch += weight(k, j)*weight(k, ell)", "ch -= weight(k, j)*weight(k, ell)"),
    ("nxt[j+1], mul(u, v)", "nxt[j+1], v"),
]


def mutate():
    original = pathlib.Path(__file__).read_bytes().decode("ascii")
    body, tail = original.split("# PHYSICAL " + "MUTATIONS", 1)
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(MUTATIONS):
            need(body.count(old) == 1 and old != new, "bad physical edit %d" % i)
            file = pathlib.Path(tmp, "mutant_%02d.py" % i)
            file.write_bytes((body.replace(old, new) + "# PHYSICAL MUTATIONS" + tail).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            res = subprocess.run([sys.executable]+flags+[str(file)], capture_output=True, timeout=30)
            need(res.returncode == 1 and b"CHECK FAILED: " in res.stderr, "survived or invalid: %d" % i)
    return "%d physical mutants killed; 0 survivors." % len(MUTATIONS)


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            print(run())
            print(mutate())
        elif not sys.argv[1:]:
            print(run())
        else:
            raise ValueError("unknown arguments")
    except (ArithmeticError, ValueError) as exc:
        print("CHECK FAILED: " + str(exc), file=sys.stderr)
        sys.exit(1)

