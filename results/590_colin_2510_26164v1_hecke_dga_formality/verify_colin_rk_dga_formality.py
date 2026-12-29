"""Integral PBW computation in the differential graded Hecke/exterior algebra."""
import functools
import itertools
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
cache = functools.lru_cache(None)


def need(truth, label):
    if not truth:
        print("FAIL:" + label, file=sys.stderr)
        raise SystemExit(13)


def inc(out, key, val):
    v = out.get(key, 0) + val
    if v:
        out[key] = v
    elif key in out:
        del out[key]


def plus(*xs):
    z = {}
    for x in xs:
        for key, val in x.items():
            inc(z, key, val)
    return z


def scale(x, c):
    return {key: c * val for key, val in x.items() if c * val}


def shift(x):
    return {(w, m, e + 1): v for (w, m, e), v in x.items()}


@cache
def swap(w, i):
    a = list(w)
    a[i], a[i + 1] = a[i + 1], a[i]
    return tuple(a)


@cache
def word(w):
    for i in range(len(w) - 1):
        if w[i] > w[i + 1]:
            return word(swap(w, i)) + (i,)
    return ()


def dot(x, j):
    out = {}
    b = 1 << j
    for (w, m, e), v in x.items():
        if m & b:
            continue
        n = bin(m >> (j + 1)).count("1")
        inc(out, (w, m | b, e), (-1) ** n * v)
    return out


def cross(x, i):
    out = {}
    a, b = 1 << i, 2 << i
    for (w, m, e), v in x.items():
        lo, hi = bool(m & a), bool(m & b)
        s = m if lo == hi else m ^ (a | b)
        sign = -1 if lo and hi else 1
        inc(out, (swap(w, i), s, e), sign * v)
        if w[i] > w[i + 1]:
            inc(out, (w, s, e + 1), sign * v)
        if hi:
            inc(out, (w, m, e + 1), v)
            if not lo:
                inc(out, (w, s, e + 1), -v)
    return out


def basis(k, m=0):
    return {(tuple(range(k)), m, 0): 1}


def mul(x, y):
    out = {}
    for (p, m, f), c in y.items():
        a = x
        for i in word(p):
            a = cross(a, i)
        for j in range(len(p)):
            if m & (1 << j):
                a = dot(a, j)
        for (w, n, e), v in a.items():
            inc(out, (w, n, e + f), v * c)
    return out


def diff(x):
    out = {}
    for (p, m, f), v in x.items():
        a, da = basis(len(p)), {}
        for i in word(p):
            da = plus(cross(da, i), dot(a, i), scale(dot(a, i + 1), -1))
            a = cross(a, i)
        for j in range(len(p)):
            if m & (1 << j):
                da = dot(da, j)
        for (w, n, e), r in da.items():
            inc(out, (w, n, e + f), v * r)
    return out


def family(k):
    one = basis(k)
    h = {1: dot(one, 0)}
    for i in range(k - 1):
        t = cross(one, i)
        ti = plus(t, scale(shift(one), -1))
        z = {}
        for j in range(1, 2 * i + 4):
            a, b, c = (h.get(j - r, {}) for r in range(3))
            z[j] = plus(a, scale(mul(ti, b), -1), cross(b, i), scale(cross(mul(ti, c), i), -1))
        h = z
    return h


def anti(x, y):
    return plus(mul(x, y), mul(y, x))


def stable(k, cap):
    one = basis(k)
    g = [dot(one, 0)] + [{} for r in range(cap)]
    for i in range(k - 1):
        t = cross(one, i)
        z = [g[0]]
        for r in range(1, cap + 1):
            z.append(plus(g[r], cross(g[r - 1], i), scale(mul(t, z[r - 1]), -1)))
        g = z
    return g


def unpack(k, g):
    f = list(g)
    for i in range(k - 1):
        f = [plus(x, shift(f[r - 1]) if r else {}, scale(f[r - 2], -1) if r >= 2 else {})
             for r, x in enumerate(f)]
    return f


def buffer(x, i, c, h):
    z = cross(x, i)
    return plus(x, scale(z, c), scale(shift(z), h))


def row(x, start, n, scalar):
    for i in range(start, start + n - 1):
        x = buffer(x, i, *scalar)
    return x


def trains(k):
    for u, c in ((2, 3), (-2, 1)):
        sc, su = (c, 0), (u, 0)
        st = (u + c, u * c)
        # R_{k+1}, with zero-based simple generators 0,...,k-1.
        a = buffer(basis(k + 1), 0, *sc)
        a = row(row(a, 1, k, st), 0, k, su)
        b = row(row(basis(k + 1), 1, k, su), 0, k, st)
        b = buffer(b, k - 1, *sc)
        need(a == b, "train")


def embed(x):
    return {(w + (len(w),), m, e): c for (w, m, e), c in x.items()}


def chain_tests(k):
    one = basis(k)
    xx = [dot(one, i) for i in range(k)]
    tt = [cross(one, i) for i in range(k - 1)]
    for i, t in enumerate(tt):
        need(mul(t, t) == plus(one, shift(t)), "quadratic")
        need(diff(t) == plus(xx[i], scale(xx[i + 1], -1)), "boundary-crossing")
        for j, x in enumerate(xx):
            tx = mul(t, x)
            xt = mul(x, t)
            if j == i:
                need(xt == dot(t, i + 1), "mixed-low")
            elif j == i + 1:
                need(xt == plus(dot(t, i), shift(plus(x, scale(xx[i], -1)))), "mixed-high")
            else:
                need(xt == tx, "mixed-far")
            need(diff(xt) == scale(mul(x, diff(t)), -1), "signed-Leibniz")
        if i:
            v = tt[i - 1]
            need(mul(t, mul(v, t)) == mul(v, mul(t, v)), "braid")
    for w in itertools.permutations(range(k)):
        a = {(w, 0, 0): 1}
        need(mul(one, a) == a, "word-rebuild")
        need(not diff(diff(a)), "boundary-square")
    for i, x in enumerate(xx):
        need(not mul(x, x), "dot-square")
        for j in range(i):
            need(not anti(x, xx[j]), "exterior")
    for i in range(k - 1):
        want = {(tuple(range(k)), 3 << i, 0): -1}
        need(dot(xx[i + 1], i) == want, "wedge-orientation")


def insert(pivots, v):
    while v:
        i = v.bit_length() - 1
        if i not in pivots:
            pivots[i] = v
            return
        v ^= pivots[i]


def cohomology_two(k, h):
    # Evaluate b=1 in F_2, with every PBW coordinate a bit.
    keys = list(itertools.product(itertools.permutations(range(k)), range(1 << k)))
    pos = {a: i for i, a in enumerate(keys)}

    def vec(x):
        v = 0
        for (w, m, e), c in x.items():
            if c % 2:
                v ^= 1 << pos[w, m]
        return v

    borders = [{} for j in range(k + 2)]
    dims = [0] * (k + 1)
    for w, m in keys:
        j = bin(m).count("1")
        dims[j] += 1
        insert(borders[j + 1], vec(diff({(w, m, 0): 1})))
    ranks = [len(d) for d in borders]
    betti = [dims[j] - ranks[j] - ranks[j + 1] for j in range(k + 1)]
    for m in range(1 << k):
        x = basis(k)
        for j in range(k):
            if m & (1 << j):
                x = mul(x, h[j + 1])
        need(not diff(x), "squarefree-closed")
        piv = borders[bin(m).count("1")]
        prev = len(piv)
        insert(piv, vec(x))
        need(len(piv) == prev + 1, "squarefree-independent-mod-boundaries")
    want = [[1, 1], [1, 2, 1], [1, 3, 3, 1], [1, 4, 6, 4, 1]][k - 1]
    need(betti == want, "full-rank-specialization")
    return tuple(betti)


def test():
    supports = [[1], [1, 3], [1, 3, 9], [1, 3, 9, 23]]
    sq = pair = closed = 0
    for k in range(1, 5):
        chain_tests(k)
        h = family(k)
        g = stable(k, k - 1)
        cohomology_two(k, h)
        f = unpack(k, g)
        for i in range(k):
            need(h[i + 1] == f[i], "normalization")
            need(len(f[i]) == supports[k - 1][i], "support-size")
            need(not diff(f[i]), "closed")
            need(not mul(f[i], f[i]), "literal-square")
            for j in range(i):
                need(not anti(f[i], f[j]), "cross-parameter")
                pair += 1
            closed += 1
            sq += 1
        if k >= 2:
            old = stable(k - 1, k - 2)
            need(all(embed(a) == b for a, b in zip(old, g)), "stable-coefficient")
            u = basis(k)
            for p in reversed(range(k - 1)):
                u = cross(u, p)
            edge = scale(plus(dot(u, 0), scale(dot(u, 1), -1)), (-1) ** (k - 1))
            actual = {key: v for key, v in h[k].items() if key[0][0] == k - 1}
            need(edge == actual, "spectral-edge")
        trains(k)
        if k == 3:
            discrepancy = plus(h[2], scale(embed(family(2)[2]), -1))
            need(discrepancy == shift(dot(basis(3), 0)), "raw-not-stable")
            need(bool(diff(h[4])) and bool(mul(h[4], h[4])), "tail-not-exterior")
    print("Integral PBW, k=1..4: closed=%d squares=%d distinct-pairs=%d" % (closed, sq, pair))
    print("Train identities: two polynomial specializations per rank, ranks 1..4.")
    print("F2,b=1: all PBW differentials and 30 squarefree monomials checked modulo boundaries.")
    print("Stable normalization and leading filtration terms agree.")
    print("Raw stabilization fails at (3,2); high tail h[3,4] need not square to zero.")


MUT = [
    ("out.get(key, 0) + val", "out.get(key, 0) - val"),
    ("(w, m, e + 1): v", "(w, m, e + 2): v"),
    ("a[i + 1], a[i]", "a[i], a[i + 1]"),
    ("+ (i,)", "+ (0,)"),
    ("b = 1 << j", "b = 2 << j"),
    ("if m & b:", "if not (m & b):"),
    ("m >> (j + 1)", "m >> (j + 2)"),
    ("(-1) ** n * v", "v"),
    ("m | b, e", "m & b, e"),
    ("1 << i, 2 << i", "1 << i, 4 << i"),
    ("if lo == hi else", "if lo != hi else"),
    ("if lo and hi else", "if lo or hi else"),
    ("(swap(w, i), s, e), sign * v", "(swap(w, i), m, e), sign * v"),
    ("if w[i] > w[i + 1]:\n            inc", "if w[i] < w[i + 1]:\n            inc"),
    ("(w, s, e + 1), sign * v", "(w, s, e + 1), -sign * v"),
    ("if hi:\n            inc", "if lo:\n            inc"),
    ("(w, m, e + 1), v", "(w, m, e + 1), -v"),
    ("(w, s, e + 1), -v", "(w, s, e + 1), v"),
    ("for i in word(p):\n            a = cross", "for i in reversed(word(p)):\n            a = cross"),
    ("e + f), v * c", "e), v * c"),
    ("dot(a, i + 1), -1", "dot(a, i + 1), 1"),
    ("cross(da, i), dot", "da, dot"),
    ("v * r)", "-v * r)"),
    ("scale(shift(one), -1)", "scale(shift(one), 1)"),
    ("scale(mul(ti, b), -1)", "scale(mul(ti, b), 1)"),
    ("cross(b, i), scale(cross", "b, scale(cross"),
    ("scale(cross(mul(ti, c), i), -1)", "scale(cross(mul(ti, c), i), 1)"),
    ("g[r], cross(g[r - 1], i)", "g[r], scale(cross(g[r - 1], i), -1)"),
    ("mul(t, z[r - 1]), -1", "mul(z[r - 1], t), -1"),
    ("scale(f[r - 2], -1)", "scale(f[r - 2], 1)"),
    ("(u + c, u * c)", "(u + c, -u * c)"),
    ("b = buffer(b, k - 1, *sc)", "b = buffer(b, 0, *sc)"),
]


def mutate():
    with open(__file__, "rb") as h:
        src = h.read().decode("ascii")
    head, tail = src.split("\nMUT = ", 1)
    args = [sys.executable, "-B", "-S"] + ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "isolated.py")
        for n, (a, b) in enumerate(MUT, 1):
            need(head.count(a) == 1, "unique-source-" + str(n))
            s = head.replace(a, b, 1) + "\nMUT = " + tail
            need(sum(x != y for x, y in zip(src.splitlines(), s.splitlines())) == 1, "one-line")
            with open(p, "wb") as f:
                f.write(s.encode("ascii"))
            proc = subprocess.run(args + [p, "--child", str(sys.flags.optimize)], capture_output=True)
            need(proc.returncode == 13 and proc.stderr.startswith(b"FAIL:"), "mutant-" + str(n))
            need(b"child-mode" not in proc.stderr, "flags-" + str(n))
            print("M%02d %s" % (n, proc.stderr.decode("ascii").strip()))
    print("Killed %d physical single-line mutations." % len(MUT))


if __name__ == "__main__":
    if "--child" in sys.argv:
        need(sys.flags.optimize == int(sys.argv[2]) and sys.flags.dont_write_bytecode
             and sys.flags.no_site, "child-mode")
    test()
    if "--mutate" in sys.argv:
        mutate()
