import itertools
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(test, name):
    if not test:
        raise ValueError("MATH:" + name)


def zero(n):
    return [[0] * n for _ in range(n)]


def eye(n):
    m = zero(n)
    for i in range(n):
        m[i][i] = 1
    return m


def lin(*terms):
    return [[sum(c * a[i][j] for c, a in terms) for j in range(len(terms[0][1]))]
            for i in range(len(terms[0][1]))]


def mul(a, b):
    out = zero(len(a))
    for i, row in enumerate(a):
        for k, h in enumerate(row):
            if h:
                for j, v in enumerate(b[k]):
                    if v:
                        out[i][j] += h * v
    return out


def br(a, b):
    return lin((1, mul(a, b)), (-1, mul(b, a)))


def rank(a):
    s = [list(row) for row in a]
    r = 0
    for j in range(len(s[0])):
        hits = [i for i in range(r, len(s)) if s[i][j]]
        if not hits:
            continue
        k = hits[0]
        s[r], s[k] = s[k], s[r]
        for i in range(r + 1, len(s)):
            if not s[i][j]:
                continue
            x, y = s[r][j], s[i][j]
            s[i] = [x * u - y * v for u, v in zip(s[i], s[r])]
            if all(isinstance(z, int) for z in s[i]):
                g = math.gcd(*s[i])
                if g > 1:
                    s[i] = [u // g for u in s[i]]
        r += 1
    return r


def profile(a):
    ranks = [len(a)]
    b = a
    while True:
        r = rank(b)
        if not r:
            break
        ck(r < ranks[-1], "nilpotence")
        ranks.append(r)
        b = mul(b, a)
    return tuple(ranks[1:])


def partition(n, p):
    ranks = (n,) + p + (0, 0)
    return tuple(k for k in range(len(p) + 1, 0, -1)
                 for _ in range(ranks[k - 1] - 2 * ranks[k] + ranks[k + 1]))


def w(i, j):
    def bar(k):
        return k + 4 if k < 4 else k - 4 if k < 8 else 8
    a = zero(9)
    a[i][bar(j)] = 1
    a[j][bar(i)] = -1
    return a


def conjug(e, v):
    v2 = mul(v, v)
    ck(not any(map(any, mul(v2, v))), "exp-truncation")
    q = Fraction(1, 2)
    return mul(lin((1, eye(9)), (1, v), (q, v2)), mul(e, lin((1, eye(9)), (-1, v), (q, v2))))


def first(a):
    return next(((i, j) for i, row in enumerate(a) for j, c in enumerate(row) if c), None)


def finite_models():
    d = [w(0, 5), w(1, 6), w(2, 7), w(2, 3)]
    words = {first(x): (x, (i,)) for i, x in enumerate(d)}
    for _ in range(4):
        for x, word in list(words.values()):
            for i, y in enumerate(d):
                z = br(x, y)
                key = first(z)
                if key and key not in words:
                    words[key] = (z, word + (i,))
    ck(len(words) == 12, "D4-positive-roots")
    identity = (0, 1, 2, 3)
    s3 = [(p[0], 1, p[1], p[2]) for p in itertools.permutations((0, 2, 3))]
    spin = [identity, (2, 1, 0, 3)]
    outer = lin((1, d[0]), (1, d[2]), (1, d[3]))
    es = [d[0], conjug(d[2], w(3, 8)), conjug(d[1], outer), conjug(d[2], w(0, 6)),
          conjug(lin((1, d[2]), (1, d[3])), w(0, 6))]
    for name, e, grp, den in zip(("B3", "B4", "G2", "D4", "B3n"), es,
                                 (s3, spin, [identity], s3, s3), (3, 2, 1, 3, 3)):
        a = zero(9)
        for (i, j), (x, word) in words.items():
            if name == "G2" and not (word.count(0) == word.count(2) == word.count(3)):
                continue
            for perm in grp:
                y = d[perm[word[0]]]
                for k in word[1:]:
                    y = br(y, d[perm[k]])
                a = lin((1, a), (Fraction(e[i][j]) * Fraction(den, x[i][j] * len(grp)), y))
        ee = lin((den, e))
        ck(first(br(a, ee)) is None, "commuting")
        yield name, a, ee


def det(m):
    if len(m) == 1:
        return m[0][0]
    return sum((-1) ** j * u * det([r[:j] + r[j + 1:] for r in m[1:]])
               for j, u in enumerate(m[0]) if u)


def minor(m, rows, cols):
    return det([[m[i][j] for j in cols] for i in rows])


def tensor_lie(a, kind, k=2):
    n = len(a)
    basis = list(itertools.combinations_with_replacement(range(n), k) if kind == "sym"
                 else itertools.combinations(range(n), k))
    index = {r: i for i, r in enumerate(basis)}
    m = zero(len(basis))
    for j, z in enumerate(basis):
        for h, b in enumerate(z):
            for i in range(n):
                if not a[i][b]:
                    continue
                s = z[:h] + (i,) + z[h + 1:]
                if kind != "sym" and len(set(s)) < k:
                    continue
                inv = sum(u > v for f, u in enumerate(s) for v in s[f + 1:])
                sign = 1 if kind == "sym" else (-1) ** inv
                m[index[tuple(sorted(s))]][j] += sign * a[i][b]
    return m


def restrict7(x):
    inds = [0, 1, 2, 4, 5, 6, 3]
    ck(not any(x[8]) and not any(row[8] for row in x), "fixed-9")
    ck(x[3] == x[7] and all(r[3] == r[7] for r in x), "fixed-8")
    return [[x[i][j] * (2 if j == 3 else 1) for j in inds] for i in inds]


def sumprof(*pairs):
    return tuple(v for i in range(max(len(p) for _, p in pairs))
                 if (v := sum(c * p[i] for c, p in pairs if i < len(p))))


def finite():
    rows = {"B3": (0, 2, 3, 5), "B4": (0, 2, 3, 5), "G2": (0, 1, 2, 3),
            "D4": (0, 1, 2, 3), "B3n": (0, 1, 2, 5)}
    dd = {"B3": [(-1, 3)], "B4": [(-1, 3)], "G2": [(-1, 4)], "D4": [(-1, 4)],
          "B3n": [(-1, 1), (-1, 3)]}
    expected = {"B3": [(4, 1), (2, 1), (2,)], "B4": [(4, 1), (4,), (2,)],
                "D4": [(4, 2), (4, 1), (2,)], "G2": [(4, 2), (4, 1), (2,)],
                "B3n": [(4, 2), (4, 1), (2, 1)]}
    for n, a, e in finite_models():
        for t in range(9):
            x = lin((1, a), (t, e))
            s = mul(x, x)
            ck(first(mul(s, x)) is None, "zero-cube")
            if n == "B3":
                ck(abs(minor(x, rows[n], (1, 3, 4, 6))) == (3 * t + 1) ** 2, "B3-det")
                ck(s[2][6] == -2, "B3-square")
            if n == "B4":
                ck(abs(minor(x, rows[n], (1, 4, 6, 7))) == (t + 1) ** 2, "B4-det-a")
                ck(abs(minor(x, (0, 2, 5, 8), (1, 4, 6, 8))) == 4 * t ** 2, "B4-det-b")
                ck(s[2][6] == 2 * (3 * t + 1), "B4-square")
            if n == "G2":
                ck(abs(minor(x, rows[n], (2, 3, 4, 5))) == t ** 2, "G2-det-a")
                ck(abs(minor(x, (0, 1, 2, 6), (2, 4, 5, 6))) == (2 * t + 1) ** 2, "G2-det-b")
                ck(abs(minor(s, (0, 1), (4, 5))) == 4 * t + 1, "G2-square")
            if n == "D4":
                ck(abs(minor(x, rows[n], (1, 4, 5, 6))) == 1, "D4-det")
                ck(abs(minor(s, (0, 2), (4, 6))) == 3 * (4 * t + 1), "D4-square")
            if n == "B3n":
                ck(abs(minor(x, rows[n], (1, 4, 5, 6))) == 16, "B3n-det")
                ck(abs(minor(s, (0, 2), (4, 6))) == 48 * (t + 1) * (3 * t + 1), "B3n-square")
        data = []
        for j, (u, v) in enumerate([(0, 1)] + dd[n] + [(1, 0)]):
            x = lin((v, a), (u, e))
            if n not in ("D4", "B4"):
                y = restrict7(x)
            elif n == "D4":
                y = [r[:8] for r in x[:8]]
            else:
                y = x
            p = profile(y)
            ref = expected[n][0 if j == 0 else 2 if v == 0 else 1]
            ck(p == ref, "projective-rank")
            adj = profile(tensor_lie(y, "alt"))
            if n == "G2":
                adj = sumprof((1, adj), (-1, p))
            data.append((partition(len(y), p), adj))
        print(n, "standard-partition/ad-ranks", data)


def shear(c):
    k = len(c)
    x = zero(2 * k)
    for i in range(k):
        for j in range(k):
            x[i][j + k] = c[i][j]
    return x


def pencil(k, lam, mu):
    return shear([[lam if i == j else mu for j in range(k)] for i in range(k)])


def weightprof(weights):
    cnt = Counter(weights)
    blocks = [j + 1 for j in range(max(cnt) + 1) for _ in range(cnt[j] - cnt[j + 2])]
    return tuple(sum(max(0, d - j) for d in blocks) for j in range(1, max(blocks)))


def fams():
    for k in range(2, 8):
        for l, m in [(1, 1), (1 - k, 1), (1, 0), (0, 1)]:
            x = pencil(k, l, m)
            r = 1 if l == m else k - 1 if l == (1 - k) * m else k
            ck(profile(x) == (r,), "Cn-shear")
            weights = [1, -1] * r + [0] * (2 * k - 2 * r)
            ww = [weights[i] + weights[j] for i, j in itertools.combinations_with_replacement(range(2*k), 2)]
            ck(profile(tensor_lie(x, "sym")) == weightprof(ww), "Cn-ad")
    print("Cn: all indicated finite witnesses k=2..7, 24 projective points")


def sl():
    for n in (2, 3, 4):
        for l, m in ((1, 1), (1, -1), (1, 0), (0, 1)):
            x = zero(2*n)
            x[0][1], x[n+1][n] = l+m, m-l
            p = profile(x)
            r = 1 if l*l == m*m else 2
            ck(p == (r,), "SL-rank")
            k = 2*n
            adj = zero(k*k)
            for i, j in itertools.product(range(k), repeat=2):
                for t in range(k):
                    adj[t*k+j][i*k+j] += x[t][i]
                    adj[i*k+t][i*k+j] -= x[j][t]
            weights = [1, -1]*r + [0]*(k-2*r)
            ck(profile(adj) == weightprof([u-v for u in weights for v in weights]), "SL-ad")
    print("SL/Sp: dimensions 4,6,8; standard and adjoint ranks")


def ortho():
    for k, m in [(1, 1), (2, 0), (2, 2), (3, 0)]:
        n = 4 * k + m
        a, b = zero(n), zero(n)
        h = 2 * k - 1
        c, z = 2 * h, n - 1
        a[0][c], a[c][h] = -1, -1
        b[0][z], b[z][h] = 1, -1
        for i in range(1, h, 2):
            a[i][h + i + 1], a[i + 1][h + i] = 1, -1
        for l, u in [(1, 1), (1, -1), (0, 1), (1, 0), (1, 2)]:
            y = lin((l, a), (u, b))
            p = profile(y)
            ref = (2 * k,) if l*l == u*u else (2, 1) if l == 0 else (2*k, 1)
            ck(p == ref, "SO-family")
            weights = [d - 1 - 2*i for d in partition(n, p) for i in range(d)]
            ww = [x + y for x, y in itertools.combinations(weights, 2)]
            ck(profile(tensor_lie(y, "alt")) == weightprof(ww), "SO-ad")
    print("SO: dimensions 5,8,10,12; includes both reflection-related very-even lines")


def f4():
    roots = [tuple(s if i == k else 0 for i in range(4)) for k in range(4) for s in (-2, 2)]
    roots += list(itertools.product((-1, 1), repeat=4))
    roots += [tuple((s if i == h else t if i == k else 0) for i in range(4))
              for h, k in itertools.combinations(range(4), 2) for s, t in itertools.product((-2, 2), repeat=2)]
    hs = [(1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1)]
    ck(len(set(roots)) == 48, "F4-roots")
    for select in [(0, 2), (0, 1, 2)]:
        k = len(select)
        data = []
        for l, m in [(1, 1), (1 - k, 1), (1, 0)]:
            x = shear([[l if i == j and i in select else m if i != j and i in select and j in select else 0
                        for j in range(3)] for i in range(3)])
            r = rank(x)
            sym = profile(tensor_lie(x, "sym"))
            w3 = profile(tensor_lie(x, "alt", 3))
            nat = profile(x)
            adj = sumprof((1, sym), (2, w3), (-2, nat))
            small = sumprof((1, profile(tensor_lie(x, "alt"))), (2, nat))
            h = tuple(map(sum, zip(*hs[:r])))
            weights = [sum(a*b for a, b in zip(root, h)) // 2 for root in roots]
            ck(weightprof(weights + [0]*4) == adj, "F4-ad-branches")
            ck(weightprof(weights[:24] + [0]*2) == small, "F4-short-weights")
            data.append((r, partition(26, small), adj))
        print("F4 rank/26-partition/ad-ranks", k, data)


def e6():
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5)]
    ac = [[2 if i == j else -1 if (min(i,j), max(i,j)) in edges else 0 for j in range(6)]
          for i in range(6)]
    unit = list(map(tuple, eye(6)))
    def pairing(x, i):
        return sum(v*h for v, h in zip(x, ac[i]))
    roots = set(unit)
    stack = list(unit)
    while stack:
        root = stack.pop()
        for i in range(6):
            h = pairing(root, i)
            z = tuple(root[j] - (h if j == i else 0) for j in range(6))
            if z not in roots:
                roots.add(z)
                stack.append(z)
    roots = sorted(roots)
    ck(len(roots) == 72, "E6-roots")
    weights = {unit[0]}
    todo = list(weights)
    while todo:
        x = todo.pop()
        for i in range(6):
            z = tuple(x[j] - x[i]*ac[i][j] for j in range(6))
            if z not in weights:
                weights.add(z)
                todo.append(z)
    weights = sorted(weights)
    ck(len(weights) == 27, "E6-minuscule")
    mats, mins = [], []
    for i in (0, 4):
        a, u = zero(78), zero(27)
        for j, beta in enumerate(roots):
            nxt = tuple(x + y for x, y in zip(beta, unit[i]))
            if not any(nxt):
                a[72+i][j] = -1
            elif nxt in roots:
                parity = beta[i] + sum(ac[i][k]*beta[k] for k in range(i))
                a[roots.index(nxt)][j] = (-1) ** (parity % 2)
        for j in range(6):
            a[roots.index(unit[i])][72+j] = -ac[i][j]
        for j, beta in enumerate(weights):
            if beta[i] == -1:
                nxt = tuple(x+y for x, y in zip(beta, ac[i]))
                u[weights.index(nxt)][j] = 1
        mats.append(a)
        mins.append(u)
    ck(not first(br(*mats)), "E6-orthogonal")
    for l, m in [(1, 1), (1, -1), (1, 0)]:
        cs = (l+m, l-m)
        adj = profile(lin(*zip(cs, mats)))
        small = profile(lin(*zip(cs, mins)))
        act = [i for i, c in zip((0, 4), cs) if c]
        ck(adj == weightprof([sum(pairing(r, i) for i in act) for r in roots] + [0]*6), "E6-ad")
        ck(small == weightprof([sum(w[i] for i in act) for w in weights]), "E6-27")
        print("E6 27-partition/ad-ranks", partition(27, small), adj)


def test():
    finite()
    fams()
    sl()
    ortho()
    f4()
    e6()
    print("PASS exact finite certificates; general steps and orbit labels are in the report.")


MUT = [
    ("(2, 1, 0, 3)]", "(0, 1, 2, 3)]"),
    ("w(3, 8)), conjug", "w(2, 8)), conjug"),
    ("(1, d[2]), (1, d[3]))\n    es", "(1, d[2]), (2, d[3]))\n    es"),
    ("(3, 2, 1, 3, 3)", "(3, 2, 1, 2, 3)"),
    ("-1, 4)], \"D4\"", "-1, 3)], \"D4\""),
    ("3 * t + 1) ** 2", "3 * t + 2) ** 2"),
    ("== -2, \"B3-square", "== 2, \"B3-square"),
    ("(t + 1) ** 2,", "(t + 2) ** 2,"),
    ("== 4 * t ** 2", "== 3 * t ** 2"),
    ("== 4 * t + 1", "== 3 * t + 1"),
    ("== 3 * (4 * t + 1)", "== 2 * (4 * t + 1)"),
    ("== 48 * (t + 1)", "== 47 * (t + 1)"),
    ("== 16, \"B3n-det", "== 15, \"B3n-det"),
    (" = l+m, m-l", " = l+m, m+l"),
    ("lam if i == j else mu", "lam if i == j else 2 * mu"),
    ("a[0][c], a[c][h] = -1, -1", "a[0][c], a[c][h] = -1, 1"),
    ("b[0][z], b[z][h] = 1, -1", "b[0][z], b[z][h] = 1, 1"),
    ("(1, sym), (2, w3), (-2, nat)", "(1, sym), (1, w3), (-2, nat)"),
    ("weights[:24] + [0]*2", "weights[:22] + [0]*2"),
    ("(3, 4), (2, 5)]", "(3, 4), (1, 5)]"),
    ("weights = {unit[0]}", "weights = {unit[1]}"),
    ("a[72+i][j] = -1", "a[72+i][j] = 0"),
    ("u[weights.index(nxt)][j] = 1", "u[weights.index(nxt)][j] = 0"),
]


def mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    core, sep, tail = src.partition("\nMUT =")
    ck(bool(sep), "mutator-split")
    changes = MUT
    state = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    env = dict(os.environ, VERIFY_FLAGS=str(state))
    flags = (["-B"] if sys.flags.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    flags += ["-" + "O"*sys.flags.optimize] if sys.flags.optimize else []
    with tempfile.TemporaryDirectory() as tmp:
        for j, (old, new) in enumerate(changes, 1):
            ck(core.count(old) == 1 and old.count("\n") == new.count("\n"), "mutation-anchor-" + str(j))
            name = Path(tmp).joinpath("m%d.py" % j)
            name.write_bytes((core.replace(old, new, 1) + sep + tail).encode("ascii"))
            r = subprocess.run([sys.executable] + flags + [str(name), "--child"], capture_output=True, env=env)
            ck(r.returncode == 19 and r.stderr.startswith(b"MATH:"), "surviving-mutant-" + str(j))
    print("PASS physical mathematical mutants %d/%d" % (len(changes), len(changes)))


if __name__ == "__main__":
    if sys.argv[1:] == ["--child"]:
        flags = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if str(flags) != os.environ["VERIFY_FLAGS"]:
            sys.exit(27)
        try:
            test()
        except ValueError as exc:
            if str(exc).startswith("MATH:"):
                print(str(exc), file=sys.stderr)
                sys.exit(19)
            raise
    elif sys.argv[1:] == ["--mutate"]:
        test()
        mutate()
    elif not sys.argv[1:]:
        test()
    else:
        sys.exit(2)
