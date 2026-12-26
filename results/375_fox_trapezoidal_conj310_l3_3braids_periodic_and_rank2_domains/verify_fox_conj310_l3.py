"""Exact checks for local differences of Alexander polynomials."""
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(cond, msg):
    if not cond:
        raise ValueError(msg)


def pm(p, q):
    ans = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            ans[i + j] += a * b
    return ans


def plus(*ps):
    v = [0] * max(map(len, ps))
    for p in ps:
        for i, a in enumerate(p):
            v[i] += a
    return v


def clean(v):
    while len(v) > 1 and not v[-1]:
        v.pop()
    return v


def sub(p, q):
    return clean(plus(p, [-x for x in q]))


def product(ns):
    p = [1]
    for n in ns:
        if n == 0:
            return [0]
        p = pm(p, [1] * n)
    return p


def shift(p, k):
    return [0] * k + p


def traceword(word):
    a, b, c, d = [1], [0], [0], [1]
    for ch in word:
        if ch == 'a':
            a, b, c, d = shift(a, 1), plus(a, b), shift(c, 1), plus(c, d)
        else:
            a, b, c, d = shift(plus(a, b), 1), b, shift(plus(c, d), 1), d
    return plus(a, d)


def burau(word):
    p = sub(sub(traceword(word), shift([1], word.count('a'))),
            shift([1], word.count('b')))
    d = len(p) - 2
    q = [0] * d
    for j in reversed(range(d)):
        q[j] = p[j + 2]
        p[j + 1] += q[j]
        p[j] -= q[j]
        p[j + 2] = 0
    check(not any(p), "inexact Alexander denominator")
    return q


def words(ns):
    ss = [('a' if i % 2 == 0 else 'b') * n for i, n in enumerate(ns)]
    return ''.join(ss), ''.join([ss[1], ss[0]] + ss[2:])


def diff(ns):
    w, v = words(ns)
    return sub(burau(w), burau(v))


def l3(ns):
    p, q, a, b, c, d = ns
    t1 = product((a, b + c + d))
    t2 = shift(product((c, a + b, d - 1)), 1)
    t3 = shift(product((a - 1, b - 1, c, d)), 2)
    return clean(shift(pm(product((p, q)), plus(t1, t2, t3)), 1))


def trapdiff(d, span):
    check(len(d) == span and d[0] == 0 and d[1] == 1, "span or endpoint")
    v = d[1:]
    check(v == v[::-1] and min(v) > 0, "reflection or sign")
    flat = False
    for a, b in zip(v[:len(v) // 2], v[1:]):
        check(a <= b and (not flat or a == b), "internal shoulder")
        flat = flat or a == b


def det(a):
    a = [r[:] for r in a]
    n = len(a)
    old, sign = 1, 1
    for i in range(n - 1):
        if not a[i][i]:
            j = next((k for k in range(i + 1, n) if a[k][i]), None)
            if j is None:
                return 0
            a[i], a[j] = a[j], a[i]
            sign = -sign
        pivot = a[i][i]
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                val, rem = divmod(a[j][k] * pivot - a[j][i] * a[i][k], old)
                check(not rem, "inexact elimination")
                a[j][k] = val
        old = pivot
    return sign * a[-1][-1]


def seifert(word, x):
    p, q = word.count('a'), word.count('b')
    m = [[0] * (p + q) for _ in range(p + q)]
    for h, n, step in ((0, p, -1), (p, q, 1)):
        for i in range(n):
            j = (i + step) % n
            m[h+i][h+i] += x + 1
            m[h+i][h+j] -= x
            m[h+j][h+i] -= 1
    i = j = 0
    for ch in word:
        if ch == 'a':
            i = (i + 1) % p
        else:
            nxt = (j + 1) % q
            for h, s in ((j, -1), (nxt, 1)):
                m[p+h][i] -= x * s
                m[i][p+h] += s
            j = nxt
    keep = [v for v in range(p + q) if v not in (0, p)]
    return det([[m[i][j] for j in keep] for i in keep])


def evaluate(p, x):
    res = 0
    for a in reversed(p):
        res = x * res + a
    return res


def period(p, q, ell):
    # Uncentered U_n(V); each term has formal degree n*(p+q).
    m = p + q
    v = plus(product((m + 1,)), shift(product((p - 1, q - 1)), 2))
    x, y = [1], clean(v)
    for _ in range(ell - 3):
        x, y = y, sub(pm(v, y), shift(x, m))
    return shift(pm(product((p, q, p, q)), y), 1)


def bilinear(r, s):
    u, v, w = r
    x, y, z = s
    a, b, c = v + w, w + u, u + v
    d, e, f = y + z, z + x, x + y
    h = u*x + u*z + v*x + v*y + w*y + w*z
    return [h-k for k in (a*d, b*d, b*e, c*e, c*f, a*f)]


def rays(p):
    return [tuple(int(i in p[:k]) for i in range(3)) for k in (1, 2, 3)]


def rank2():
    perms = list(itertools.permutations(range(3)))
    lower = [[None] * 3 for _ in range(3)]
    for l, r in itertools.product(perms, repeat=2):
        g, h = rays(l), rays(r)
        safe = [j for j in range(6) if all(bilinear(a, b)[j] >= 0
                for a in g for b in h)]
        check(bool(safe), "rank chamber empty")
        for i, a in enumerate((tuple(2*x for x in g[1]), (2, 2, 2), (1, 1, 1))):
            for k, b in enumerate((tuple(2*x for x in h[1]), (2, 2, 2), (1, 1, 1))):
                e = bilinear(a, b)
                bound = max(e[j] for j in safe)
                old = lower[i][k]
                lower[i][k] = bound if old is None else min(old, bound)
    check(lower == [[4, 8, 4], [8, 8, 4], [4, 4, 2]], "rank lower table")
    return len(perms)**2


def divexact(a, b):
    q, r = divmod(a, b)
    check(not r, "nonintegral triangle")
    return q


def triangle(r, skew):
    u, v, w = r
    a, b, c = v + w, w + u, u + v
    return [[divexact(a, 2), -divexact(a+b-c+2*skew, 4)],
            [-divexact(a+b-c-2*skew, 4), divexact(b, 2)]]


def rankdet(p, q, interface, x):
    m = [[0]*4 for _ in range(4)]
    for i, j in itertools.product(range(2), repeat=2):
        m[i][j] = x*p[i][j]+p[j][i]
        m[2+i][2+j] = x*q[i][j]+q[j][i]
        m[i][2+j] = interface[j][i]
        m[2+i][j] = -x*interface[i][j]
    return det(m)


def rankmat():
    base = ((0,2,2), (2,4,0), (4,2,2), (1,1,1), (3,1,1), (3,5,1))
    full = [[1,-1], [0,1]]
    ports = ((0,-1), (1,0), (-1,1))
    cases = 0
    for r, s in itertools.product(base, repeat=2):
        dr, ds = r[0] % 2, s[0] % 2
        p, q = triangle(r, dr), triangle(s, -ds)
        es = [divexact(v + 2*dr*ds, 4) for v in bilinear(r, s)]
        check(max(es) >= 1, "six moves all failed")
        for x in (0, 1, 2, 3, 4):
            total = rankdet(p, q, full, x)
            for h, (i, j) in enumerate(((0,0),(0,1),(1,1),(1,2),(2,2),(2,0))):
                one = [[a*b for b in ports[j]] for a in ports[i]]
                polynomial = es[h]*x*(x+1)**2 + (1-2*dr*ds)*x*x
                check(total-rankdet(p,q,one,x) == polynomial, "six-port determinant")
        cases += 6
    r,s = (3,1,1),(1,3,1)
    bad = [divexact(h+2, 4) for h in bilinear(r,s)]
    check(sorted(bad) == [0,0,2,2,2,2], "ten-crossing multiplicity")
    return cases


def run():
    n3 = 0
    for ns in itertools.product(range(1, 4), repeat=6):
        d = diff(ns)
        check(d == l3(ns), "length-three identity")
        trapdiff(d, sum(ns)-2)
        n3 += 1
    np = 0
    for p, q, ell in itertools.product(range(1, 5), range(1, 5), range(3, 10)):
        ns = (p, q) * ell
        d = diff(ns)
        check(d == period(p, q, ell), "periodic identity")
        trapdiff(d, sum(ns)-2)
        np += 1
    nmat = 0
    for ns in ((1,)*6, (1,2,3,1,1,2), (2,1,1,3,2,1,1,2),
               (1,2,1,2,1,1,2,2,1,1)):
        for j in range(len(ns)):
            rot = ns[j:] + ns[:j]
            orig, swapped = words(rot)
            for w in (orig, swapped):
                b = burau(w)
                for x in range(len(w)-1):
                    check(seifert(w, x) == evaluate(b, x), "two-cycle determinant")
                nmat += 1
    # At least n-1 distinct integer points for degree <= n-2.
    check(sub([4,16,24,16,4], [4,16,25,16,4]) == [0,0,-1],
          "known bad swap")
    print("PASS l3=%d periodic=%d independent_block_identities=%d chambers=%d six_port_identities=%d" %
          (n3, np, nmat, rank2(), rankmat()))


def mutate():
    source = Path(__file__).read_text(encoding="ascii")
    cases = [
        ("c, a + b, d - 1", "c, a + b, d"),
        ("a - 1, b - 1, c, d", "a - 1, b, c, d"),
        ("product((a, b + c + d))", "product((a, b + c + d - 1))"),
        ("sub(pm(v, y), shift(x, m))", "plus(pm(v, y), shift(x, m))"),
        ("m[p+h][i] -= x * s", "m[p+h][i] += x * s"),
        ("(p, q, 1)", "(p, q, -1)"),
        ("h = u*x + u*z", "h = u*x - u*z"),
        ("4, 4, 2]],", "4, 4, 3]],"),
        ("(1-2*dr*ds)*x*x", "(1+2*dr*ds)*x*x"),
        ("[0,0,2,2,2,2]", "[0,2,2,2,2,2]"),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        for i, (before, after) in enumerate(cases):
            check(source.count(before) == 2, "mutation anchor count")
            # Mutate the executable occurrence, not the mutation table.
            f = Path(os.path.join(tmp, "m%d.py" % i))
            f.write_bytes(source.replace(before, after, 1).encode("ascii"))
            for opts in (["-B", "-S"], ["-B", "-S", "-O"]):
                proc = subprocess.run([sys.executable]+opts+[str(f)],
                                      capture_output=True)
                check(proc.returncode != 0 and b"ValueError" in proc.stderr,
                      "surviving mutant %d" % i)
    print("PASS mutations=%d modes=2" % len(cases))


if __name__ == "__main__":
    run()
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    else:
        check(not sys.argv[1:], "unknown option")
