"""Finite exact F5 polynomial model; not a field-generic proof."""
import sys
from pathlib import Path
from math import factorial

class CheckError(Exception):
    pass

def ck(test, name):
    if not test:
        raise CheckError(name)

def poly(items):
    ans = {}
    for key, c in items:
        ans[key] = (ans.get(key, 0) + c) % 5
    return {key: c for key, c in ans.items() if c != 0}

O = (0, 0, 0)
ONE = {O: 1}
V = tuple({tuple(int(j == i) for j in range(3)): 1} for i in range(3))

def plus(p, q):
    return poly(list(p.items()) + list(q.items()))

def scale(a, p):
    return poly((k, a * c) for k, c in p.items())

def times(p, q):
    return poly((tuple(i + j for i, j in zip(k, l)), c * d) for k, c in p.items() for l, d in q.items())

def power(p, n):
    r = ONE
    for _ in range(n):
        r = times(r, p)
    return r

def ev(p, F):
    ans = {}
    for k, c in p.items():
        v = {O: c}
        for i, n in enumerate(k):
            v = times(v, power(F[i], n))
        ans = plus(ans, v)
    return ans

def apply(F, letter):
    i, a, p = letter
    out = list(F)
    out[i] = plus(scale(a, F[i]), ev(p, F))
    return tuple(out)

def execute(F, word):
    for b in word:
        F = apply(F, b)
    return F

def inv(b):
    i, a, p = b
    u = pow(a, 3, 5)
    return i, u, scale(-u, p)

def read(p, i):
    return any(k[i] > 0 for k in p)

def merge(b, e):
    return b[0], b[1] * e[1] % 5, plus(scale(e[1], b[2]), e[2])

def fuse(a, s):
    out = []
    for n, b in enumerate(s):
        if b[0] == a[0]:
            return out + [merge(a, b)] + s[n + 1:]
        if not read(b[2], a[0]):
            out.append(b)
            a = a[0], a[1], ev(a[2], apply(V, inv(b)))
        elif not read(a[2], b[0]):
            out.append((b[0], b[1], ev(b[2], apply(V, a))))
        else:
            return None
    return None

def refactor(a, s):
    if len(s) < 2:
        return None
    if s[0][0] != s[1][0]:
        if len(s) < 3:
            return None
        b, d, c = s[:3]
        if not read(d[2], b[0]):
            u, v = d, (b[0], b[1], ev(b[2], apply(V, inv(d))))
        elif not read(b[2], d[0]):
            u, v = (d[0], d[1], ev(d[2], apply(V, b))), b
        else:
            return None
        if v[0] != c[0]:
            return None
        h = v[0], 1, ONE
        return fuse(a, [u, h, merge(inv(h), merge(v, c))] + s[3:])
    b, d = s[:2]
    h = b[0], 1, ONE
    k = merge(inv(h), merge(b, d))
    return fuse(a, [h, k] + s[2:])

def degree(p):
    return max((sum(k) for k in p), default=0)

def total(F):
    return sum(degree(p) for p in F)

def slice_at(p, H):
    return {k: c for k, c in p.items() if sum(k) == H}

def minor(p, q, i, k, j, m):
    return (p.get(i, 0) * q.get(m, 0) - p.get(k, 0) * q.get(j, 0)) % 5

def digit(k):
    return tuple(n % 5 for n in k)

def bucket(p, r):
    return {tuple(n // 5 for n in k): c for k, c in p.items() if digit(k) == r}

def jet(c, delta):
    return power(plus(scale(c, ONE), scale(delta, V[2])), 5)

def vfive(n):
    ck(n > 0, "positive valuation input")
    v = 0
    while n % 5 == 0:
        v += 1
        n //= 5
    return v

def deriv(p, i):
    return poly((tuple(e - int(i == j) for j, e in enumerate(k)), c * k[i]) for k, c in p.items() if k[i] > 0)

def det(F):
    W = [[deriv(p, i) for i in range(3)] for p in F]
    ans = {}
    for i in range(3):
        for j, sign in (((i + 1) % 3, 1), ((i + 2) % 3, -1)):
            k = 3 - i - j
            ans = plus(ans, scale(sign, times(W[0][i], times(W[1][j], W[2][k]))))
    return ans

def checks():
    x, y, z = V
    a = (0, 1, power(y, 2))
    b = (1, 1, x)
    d = (1, 1, plus(scale(4, x), z))
    e = (0, 1, y)
    ck(inv((2, 2, ONE)) == (2, 3, scale(2, ONE)), "true field inverse")
    ck(merge((1, 2, x), (1, 3, z)) == (1, 1, plus(scale(3, x), z)), "scale composition")
    ck(set(j for j in range(3) if read(d[2], j)) == {0, 2}, "read support")
    ck(fuse(a, [b, d, e]) is None and refactor(a, [b, e]) is None, "true mutual read")
    ck(fuse((0, 1, z), [b, e]) == [(1, 1, plus(x, z)), (0, 1, plus(z, y))], "backward braid")
    ck(refactor(a, [b, d]) is None, "missing merge target")
    for n in (0, 1, 2, 3, 8):
        s = [b, d] + [(1, 1, z)] * n + [e, (2, 2, ONE)]
        t = refactor(a, s)
        ck(t is not None and len(t) == len(s), "one letter saved")
        ck(t[0] == (1, 1, ONE) and t[1] == (1, 1, plus(z, scale(4, ONE))), "split translated passive pair")
        for F in (V, (plus(x, z), plus(y, ONE), plus(z, power(x, 2)))):
            ck(execute(F, [a] + s) == execute(F, t), "arbitrary starting frame")
    bridge = (2, 1, plus(y, scale(4, x)))
    woven = [a, b, bridge, d, e]
    ck(fuse(a, woven[1:]) is None, "woven initial mutual feedback")
    axes = [w[0] for w in woven]
    for m in range(len(woven)):
        for n in range(m + 1, len(woven)):
            if axes[m] == axes[n]:
                ck(any(w[0] == axes[m] or read(w[2], axes[m]) for w in woven[m + 1:n]), "no frozen clear corridor")
    t2 = refactor(a, woven[1:])
    ck(t2 is not None and len(t2) == 4 and execute(V, t2) == execute(V, woven), "nonadjacent passive factorization")
    t = refactor(a, [b, d, e])
    ck(t[-1] == (0, 1, plus(power(plus(y, scale(4, z)), 2), y)), "pulled correction")
    ck(execute(V, t) == (plus(x, plus(power(y, 2), plus(y, z))), plus(y, z), z), "explicit triple")
    P = {(7, 0, 0): 1, (0, 0, 7): 2, (2, 0, 5): 3}
    U = x, plus(y, P), z
    A, E, S = (0, 1, y), (1, 1, scale(4, x)), (2, 1, ONE)
    V0 = apply(U, A)
    Z = apply(V0, S)
    W = apply(Z, E)
    ck([total(v) for v in (U, V0, Z, W)] == [9, 15, 15, 9], "real cross roof")
    ck(execute(U, [A, E]) != execute(U, [E, A]), "noncommuting endpoints")
    L, R = slice_at(V0[0], 7), slice_at(Z[1], 7)
    C, D = slice_at(ev(inv(A)[2], V0), 7), slice_at(ev(E[2], Z), 7)
    ck(L == R == P and C == D == scale(4, P), "two cancellations at leading faces")
    i, k, j, m = (7, 0, 0), (0, 0, 7), (7, 0, 0), (2, 0, 5)
    ck(minor(C, D, i, k, j, m) == minor(L, R, i, k, j, m) == 1, "four-index product")
    ck(minor(C, plus(D, {m: 1}), i, k, j, m) == 0, "false scalar-match correction rejected")
    Q = plus(plus(y, power(z, 2)), plus(ONE, scale(3, x)))
    full = plus({(6, 7, 8): 4, (10, 0, 0): 1, (0, 0, 5): 2}, det((power(x, 2), y, z)))
    ck(det((power(x, 2), y, z)) == scale(2, x), "actual three-form")
    ck(det((y, x, z)) == scale(4, ONE), "three-form sign")
    ck(digit((6, 7, 8)) == (1, 2, 3) and bucket(full, (1, 2, 3)) == {(1, 1, 1): 4}, "digit and quotient")
    shifted = plus(full, power(Q, 5))
    for r in ((a, b, c) for a in range(5) for b in range(5) for c in range(5)):
        target = plus(bucket(full, r), Q) if r == O else bucket(full, r)
        ck(bucket(shifted, r) == target, "all 125 residue vectors")
    for c in range(5):
        for u in range(5):
            got = jet(c, u)
            ck(got == poly([(O, c), ((0, 0, 5), u)]), "four dead jets and pure fifth")
    ck([vfive(factorial(l)) for l in (1, 2, 3, 4, 5, 10, 25)] == [0, 0, 0, 0, 1, 2, 6], "factorial jump")

def controls(src):
    table = [
        ("b[1] * " + "e[1] % 5", "b[1] + e[1]"),
        ("scale(e[" + "1], b[2])", "scale(b[1], b[2])"),
        ("out + [merge(a," + " b)] + s[n + 1:]", "out + [merge(a, b)]"),
        ("if not read(" + "b[2], a[0]):", "if read(b[2], a[0]):"),
        ("ev(a[2], appl" + "y(V, inv(b)))", "ev(a[2], apply(V, b))"),
        ("ev(b[2], a" + "pply(V, a))", "ev(b[2], apply(V, inv(a)))"),
        ("s[0][0] !" + "= s[1][0]", "s[0][0] == s[1][0]"),
        ("h = b[0]" + ", 1, ONE", "h = b[0], 1, {}"),
        ("merge(inv(h)," + " merge(b, d))", "merge(h, merge(b, d))"),
        ("[h, k] " + "+ s[2:]", "[h, k] + s[3:]"),
        ("sum(degree(p" + ") for p in F)", "max(degree(p) for p in F)"),
        ("if sum(" + "k) == H", "if sum(k) < H"),
        ("* q.get(m, 0)" + " - p.get(k, 0)", "* q.get(m, 0) + p.get(k, 0)"),
        ("tuple(n % 5" + " for n in k)", "tuple(n % 4 for n in k)"),
        ("tuple(n // 5" + " for n in k)", "tuple(n // 3 for n in k)"),
        ("scale(delta" + ", V[2])), 5)", "scale(delta, V[2])), 4)"),
        ("v +" + "= 1", "v += 2"),
        ("c * k[i" + "]) for k", "c) for k"),
        ("((i + 2)" + " % 3, -1)", "((i + 2) % 3, 1)"),
        ("pow(a," + " 3, 5)", "pow(a, 2, 5)"),
    ]
    start, end = src.split("def " + "checks():", 1)
    for a, b in table:
        ck(start.count(a) == 1, "source anchor ambiguous: " + a)
        ns = {"__name__": "candidate"}
        exec(compile(start.replace(a, b) + "def checks():" + end, "<candidate>", "exec"), ns)
        try:
            ns["checks"]()
        except ns["CheckError"]:
            continue
        raise CheckError("surviving mutant: " + a)
    return len(table)

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    ck(sys.version_info[:2] >= (3, 9), "Python 3.9+ required")
    checks()
    n = controls(Path(__file__).read_text(encoding="utf-8"))
    print("feedback_corridors=5 woven_no_clear_corridor=1 cross_roof=9,15,15,9 digit_vectors=125 jet_cases=25 controls={}".format(n))

if __name__ == "__main__":
    main()
