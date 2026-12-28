"""Exact sparse shift-operator comparison, characteristic zero."""
import ast
import itertools
import os
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(flag, desc):
    if not flag:
        raise ValueError(desc)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def vec(s):
    return tuple({"-": -1, "=": -2}.get(c, int(c) if c.isdigit() else 0) for c in s)


def clean(d):
    return {k: v for k, v in d.items() if v}


def prod(p, r):
    z = defaultdict(int)
    for (a, b, t, e), c in p.items():
        for (v, w, u, f), d in r.items():
            key = (add(a, v), add(b, w), add(t, u), e + f + dot(b, v))
            z[key] += c * d
    return clean(z)


def comb(*pairs):
    z = defaultdict(int)
    for c, p in pairs:
        for k, v in p.items():
            z[k] += c * v
    return clean(z)


def term(a, b, t, e=0, c=1):
    return {(vec(a), vec(b), vec(t), e): c}


def qshift(p, e):
    return {(a, b, t, d + e): c for (a, b, t, d), c in p.items()}


ONE = term("000", "000", "00")
# phase is power of i, where i is sqrt(-1).
Y = (
    (3, "1-0", "010", "00"),  # Y1
    (2, "000", "0=0", "00"),  # Y2
    (3, "001", "00-", "01"),  # Y3
    (3, "-00", "100", "00"),  # Y4
    (2, "000", "=00", "00"),  # Y5
    (2, "-1-", "101", "00"),  # Y6
    (2, "000", "00=", "00"),  # Y7
    (3, "100", "--1", "10"),  # Y8
    (2, "1-1", "12-", "=0"),  # Y9
    (2, "000", "002", "0="),  # Y10
)
# Arrows with integer twice-weight. Unlisted entries follow by skew-symmetry or zero.
EDGES = [(1, 2, 2), (1, 4, 1), (2, 6, 2), (3, 8, 1), (3, 10, 2), (4, 5, 2),
         (5, 1, 2), (5, 8, 2), (5, 9, 2), (6, 5, 2), (6, 7, 2), (7, 3, 2),
         (7, 9, 2), (8, 6, 2), (9, 2, 2), (9, 4, 2), (9, 10, 2), (10, 6, 2)]
WORDS = {
    "E1": [(8,), (8, 6), (8, 6, 7), (8, 6, 7, 9)],
    "E2": [(3,), (3, 10), (3, 10, 6), (3, 10, 6, 5)],
    "F1": [(4,), (4, 5)],
    "F2": [(1,), (1, 2), (1, 2, 6), (1, 2, 6, 7)],
    "K1": [(4, 6, 7, 8, 9)],
    "K2": [(1, 3, 5, 6, 10)],
    "L1": [(4, 5, 8)],
    "L2": [(1, 2, 3, 6, 7)],
}
# Exact target terms, aligned with source prefix ordering, not obtained by multiplication.
TARGET = {
    "E1": [(1, "100", "--1", "10"), (-1, "01-", "0-2", "10"),
           (1, "01-", "0-0", "10"), (-1, "100", "11-", "-0")],
    "E2": [(1, "001", "00-", "01"), (-1, "001", "001", "0-"),
           (1, "-10", "102", "0-"), (-1, "-10", "-02", "0-")],
    "F1": [(1, "-00", "100", "00"), (-1, "-00", "-00", "00")],
    "F2": [(1, "1-0", "010", "00"), (-1, "1-0", "0-0", "00"),
           (1, "00-", "1-1", "00"), (-1, "00-", "1--", "00")],
    "K1": [(1, "000", "21-", "-0")],
    "K2": [(1, "000", "-12", "0-")],
    "L1": [(1, "000", "=-1", "10")],
    "L2": [(1, "000", "1-=", "01")],
}


def mon(word, root):
    p = ONE
    phase = int(root)
    for n in word:
        j, a, b, t = Y[n - 1]
        phase += j
        p = prod(p, term(a, b, t))
    ck(phase % 2 == 0, "phase")
    return comb((1 - 2 * ((phase % 4) // 2), p))


def skew(i, j):
    d = {(u, v): w for u, v, w in EDGES}
    return d.get((i, j), 0) - d.get((j, i), 0)


def relations(G):
    ans = {}
    def rec(name, a, b):
        ans[name] = comb((1, a), (-1, b))
    cart = [[2, -1], [-1, 2]]
    for i, j in itertools.product(range(2), repeat=2):
        si, sj = str(i + 1), str(j + 1)
        for k in ("K", "L"):
            for l in ("K", "L"):
                a, b = G[k + si], G[l + sj]
                rec(k + si + l + sj, prod(a, b), prod(b, a))
            for r in ("E", "F"):
                a, b = G[k + si], G[r + sj]
                d = cart[i][j] * (1 if k == "K" else -1) * (1 if r == "E" else -1)
                rec(k + si + r + sj, prod(a, b), qshift(prod(b, a), d))
        a, b = G["E" + si], G["F" + sj]
        h = comb((1, G["K" + si]), (-1, G["L" + si])) if i == j else {}
        comm = comb((1, prod(a, b)), (-1, prod(b, a)))
        rec("C" + si + sj, comm, comb((1, qshift(h, 1)), (-1, qshift(h, -1))))
        if i != j:
            for r in ("E", "F"):
                a, b = G[r + si], G[r + sj]
                aba = prod(prod(a, b), a)
                rec("S" + r + si + sj, comb((1, prod(prod(a, a), b)), (1, prod(b, prod(a, a)))),
                    comb((1, qshift(aba, 1)), (1, qshift(aba, -1))))
    for i in ("1", "2"):
        rec("Inv" + i, prod(G["K" + i], G["L" + i]), ONE)
    return ans


OLD = [(9, 4, 2), (1, 4, 1), (4, 5, 2), (5, 1, 2), (1, 2, 2), (2, 5, 2),
       (5, 9, 2), (9, 7, 2), (7, 8, 2), (8, 9, 2), (8, 3, 1), (2, 3, 2),
       (3, 7, 2), (5, 6, 2), (6, 7, 2), (7, 2, 2), (7, 10, 2), (10, 5, 2)]
OLDWORDS = {
    "E1": [(8,), (8, 9)], "K1": [(8, 9, 4)],
    "E2": [(3,), (3, 7), (3, 7, 10), (3, 7, 10, 5)], "K2": [(3, 7, 10, 5, 1)],
    "F1": [(4,), (4, 5), (4, 5, 6), (4, 5, 6, 7)], "L1": [(4, 5, 6, 7, 8)],
    "F2": [(1,), (1, 2)], "L2": [(1, 2, 3)],
}
KSTAR = (0, -1, 0, 0, -1, 0, -1, 0, -2, -1)


def matrix(edges):
    m = [[0] * 10 for _ in range(10)]
    for i, j, d in edges:
        m[i - 1][j - 1], m[j - 1][i - 1] = d, -d
    return m


def mutate_matrix(m, k):
    def entry(i, j):
        if k in (i, j):
            return -m[i][j]
        x, y = m[i][k], m[k][j]
        return m[i][j] + (max(x, 0) * max(y, 0) - max(-x, 0) * max(-y, 0)) // 2
    return [[entry(i, j) for j in range(10)] for i in range(10)]


def weight(word):
    return tuple(word.count(n) for n in range(1, 11))


def twice_c(word, m):
    return sum(m[i - 1][j - 1] for z, i in enumerate(word) for j in word[z + 1:])


def torus_mutate(P, m, k):
    # m is TWICE the destination exchange matrix. Each binomial division is exact.
    ck(all(n % 2 == 0 for n in m[k]), "mutable row integrality")
    row = [n // 2 for n in m[k]]
    groups = defaultdict(lambda: defaultdict(int))
    for (p, d), c in P.items():
        root = tuple(0 if j == k else e for j, e in enumerate(p))
        r = dot(row, root)
        l = -p[k] + sum(x * max(y, 0) for x, y in zip(root, row))
        groups[root, r][l, d - r * l] += c
    ans = defaultdict(int)
    for (root, r), poly in groups.items():
        poly = clean(poly)
        for s in range(abs(r)):
            odd = 2 * s + 1
            if r < 0:
                d = defaultdict(int, poly)
                for (l, f), c in poly.items():
                    d[l + 1, f + odd] += c
                poly = clean(d)
            else:
                low = min(l for l, f in poly)
                d = defaultdict(int)
                while poly:
                    l, f = max(poly)
                    ck(l > low, "binomial does not divide")
                    c = poly.pop((l, f))
                    d[l - 1, f + odd] += c
                    t = l - 1, f + odd
                    poly[t] = poly.get(t, 0) - c
                    if not poly[t]:
                        del poly[t]
                poly = clean(d)
        for (l, d), c in poly.items():
            p = list(root)
            p[k] = l
            ans[tuple(p), d + r * l] += c
    return clean(ans)


def prior_target():
    # Awata-Noumi-Odake Theorem I at n=3. A diagonal exponent is (N1,N2,N3,lambda1,lambda2).
    zero = (0,) * 5
    coords = {(1, 2): 0, (1, 3): 1, (2, 3): 2}

    def basis(j):
        return tuple(int(i == j) for i in range(5))

    def neg(x):
        return tuple(-a for a in x)

    def sub(x, y):
        return add(x, neg(y))

    def th(i, j):
        return basis(coords[i, j]) if i != j else zero

    def interval(a, b, fun):
        val = zero
        for j in range(a, b + 1):
            val = add(val, fun(j))
        return val

    def diag(x):
        return {((0, 0, 0), x[:3], x[3:], 0): 1}

    def diff(x):
        return comb((1, diag(x)), (-1, diag(neg(x))))

    def xm(x):
        return {(x[:3], (0, 0, 0), (0, 0), 0): 1}

    G = {}
    for i in (1, 2):
        si = str(i)
        lam = basis(i + 2)
        mid = th(i, i + 1)
        def left(j):
            return sub(th(j, i), th(j, i + 1))
        def right(j):
            return sub(th(i + 1, j), th(i, j))
        tail = interval(i + 2, 3, right)
        h = add(sub(sub(lam, mid), mid), tail)
        H = add(h, interval(1, i - 1, left))
        G["K" + si], G["L" + si] = diag(neg(H)), diag(H)
        ee, ff = [], []
        for k in range(1, i + 1):
            x = sub(th(k, i), th(k, i + 1))
            # The prefix counts only previous rows: it commutes with this x-ratio.
            b = interval(1, k - 1, left)
            ee.append((1, prod(xm(x), prod(diag(b), diff(th(k, i + 1))))))
        for k in range(1, i):
            x = sub(th(k, i + 1), th(k, i))
            b = neg(add(h, interval(k + 1, i - 1, left)))
            ff.append((1, prod(xm(x), prod(diff(th(k, i)), diag(b)))))
        ff.append((1, prod(xm(mid), diff(add(sub(lam, mid), tail)))))
        for k in range(i + 2, 4):
            x = sub(th(i, k), th(i + 1, k))
            b = add(lam, interval(k, 3, right))
            ff.append((-1, prod(xm(x), prod(diff(th(i + 1, k)), diag(b)))))
        G["F" + si], G["E" + si] = comb(*ee), comb(*ff)
    return G


def check_kernel():
    columns = [vec(a) + vec(b) + vec(t) for _, a, b, t in Y]
    for j, name in enumerate(("1", "2")):
        w = weight(WORDS["K" + name][0] + WORDS["L" + name][0])
        ck(w[8:] == ((1, 0) if j == 0 else (0, 1)), "kernel pivot")
        ck(not any(dot(w, row) for row in zip(*columns)), "kernel relation")
    # Integer determinant by fraction-free minors, columns transposed (same determinant).
    def det(m):
        if len(m) == 1:
            return m[0][0]
        return sum((-1) ** j * x * det([a[:j] + a[j + 1:] for a in m[1:]])
                   for j, x in enumerate(m[0]) if x)
    ck(det(columns[:8]) == 8, "rank-eight exponent matrix")


def run():
    m0 = matrix(OLD)
    m1 = mutate_matrix(m0, 6)
    m2 = mutate_matrix(m1, 5)
    ck(m2 == matrix(EDGES), "mutated quiver")
    for i, j in itertools.combinations(range(1, 11), 2):
        _, a, b, _ = Y[i - 1]
        _, v, w, _ = Y[j - 1]
        ck(dot(vec(b), vec(v)) - dot(vec(w), vec(a)) == -skew(i, j), "torus pairing")
    print("Seed: 45 pairings; two exchange mutations 7,6.")
    # Show every entry of the equation system, not a numerical evaluation of q.
    G, universal, rows = {}, {}, []
    for name, terms in TARGET.items():
        root = name[0] in "EF"
        initial = {}
        for j, w in enumerate(OLDWORDS[name]):
            exp = j if root else len(w) - 1
            ck(2 * exp == twice_c(w, m0), "old Weyl coefficient")
            initial[weight(w), 0] = 1
        step = torus_mutate(initial, m1, 6)
        image = torus_mutate(step, m2, 5)
        ck(image == {(weight(w), 0): 1 for w in WORDS[name]}, "quantum mutations")
        target = [term(a, b, t, c=c) for c, a, b, t in terms]
        G[name] = comb(*[(1, p) for p in target])
        ck(len(target) == len(G[name]) == len(WORDS[name]), "distinct supports")
        terms_all = []
        parts = []
        for w, p in zip(WORDS[name], target):
            m = mon(w, root)
            e = next(iter(m))[3]
            ck(qshift(m, -e) == p, "generator support or sign")
            h = twice_c(w, m2)
            ck(h % 2 == 0, "integrality")
            half = h // 2
            s = weight(w)
            rows.append((s, -e - half))
            ck(qshift(m, half + dot(s, KSTAR)) == p, "generator coefficient")
            u = {(a, b, t + s, f + half): c for (a, b, t, f), c in m.items()}
            terms_all.append((1, u))
            parts.append((e, half, -e - half))
        universal[name] = comb(*terms_all)
        print(name, "rows (normal, Weyl, rhs):", parts)
    # Unit-pivot integer elimination proves uniqueness without bounded search.
    solved = {}
    for _ in range(10):
        for s, rhs in rows:
            missing = [i for i, a in enumerate(s) if a and i not in solved]
            if len(missing) == 1 and s[missing[0]] == 1:
                solved[missing[0]] = rhs - sum(s[i] * a for i, a in solved.items())
    ck(tuple(solved.get(i) for i in range(10)) == KSTAR, "unique unit pivots")
    ck(prior_target() == G, "prior Theorem I at n=3")
    check_kernel()
    print("Theorem I specialization: 8 images; exponent matrix minor determinant = 8.")
    R = relations(G)
    ck(len(R) == 42 and not any(R.values()), "target double relations")
    R = relations(universal)
    ck(all(not p for k, p in R.items() if not k.startswith("Inv")), "symbolic-k double relations")
    for i in range(2):
        a, b = universal["K" + str(i + 1)], universal["L" + str(i + 1)]
        elem = prod(a, b)
        (x, shift, ex, d), c = next(iter(elem.items()))
        ck(len(elem) == 1 and c == 1 and not any(x + shift + ex[:2]), "central Cartan pair")
        ck(d + dot(ex[2:], KSTAR) == 0, "inverse Cartan constraint")
    # The full initial torus only maps to the x-localization.
    ck(Y[3][1] == "-00", "localized intermediate")
    # Commutative specialization q=1, x=1, D=i, T=-1. All ten phases are positive.
    for phase, a, b, t in Y:
        ck((phase + sum(vec(b)) + 2 * sum(vec(t))) % 4 == 0, "positive mutation chart")
    print("Unique k =", KSTAR)
    print("Formal-k: 40 defining comparisons; at k*: 40 plus two inverse constraints.")
    print("All 18 coefficients and both ordered Serre pairs, in E and in F, verified.")


def variants(src):
    module = ast.parse(src)
    named = {n.targets[0].id: n.value for n in module.body
             if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)}
    changes = []
    for j, entry in enumerate(named["Y"].elts, 1):
        node = entry.elts[0]
        changes.append(("Y-phase-%02d" % j, node, str((node.value + 2) % 4)))
    for j, entry in enumerate(named["EDGES"].elts, 1):
        node = entry.elts[2]
        changes.append(("quiver-%02d" % j, node, str(3 - node.value)))
    for key, vals in zip(named["TARGET"].keys, named["TARGET"].values):
        for j, entry in enumerate(vals.elts, 1):
            node = entry.elts[0]
            changes.append(("%s-coeff-%02d" % (key.value, j), node, str(-ast.literal_eval(node))))
    for i, node in enumerate(named["KSTAR"].elts):
        changes.append(("solution-%02d" % (i + 1), node, str(1 + ast.literal_eval(node))))
    # Logic mutations probe the quantum (not just classical) lift, the cocycle and source relations.
    logic = [
        ("weyl-cocycle", "e + f + dot(b, v)", "e + f - dot(b, v)"),
        ("mutation-shift", "d - r * l", "d + r * l"),
        ("mutation-binomial", "odd = 2 * s + 1", "odd = 2 * s + 2"),
        ("cartan", "cart = [[2, -1]", "cart = [[3, -1]"),
        ("serre", "qshift(aba, -1)", "qshift(aba, -2)"),
        ("commutator", "qshift(h, -1)", "qshift(h, -2)"),
    ]
    lines = src.splitlines(keepends=True)
    for label, n, replacement in changes:
        ck(n.lineno == n.end_lineno, "mutation span")
        alt = lines[:]
        line = alt[n.lineno - 1]
        alt[n.lineno - 1] = line[:n.col_offset] + replacement + line[n.end_col_offset:]
        yield label, "".join(alt)
    for label, before, after in logic:
        yield label, src.replace(before, after, 1)


def mutate_self():
    src = Path(__file__).read_bytes().decode("ascii")
    with tempfile.TemporaryDirectory() as d:
        flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
        names = []
        for name, mutant in variants(src):
            filename = os.path.join(d, name + ".py")
            with open(filename, "wb") as fp:
                fp.write(mutant.encode("ascii"))
            out = subprocess.run([sys.executable] + flags + [filename], capture_output=True, check=False)
            ck(out.returncode == 2 and b"REJECT:" in out.stdout and not out.stderr, "surviving mutation " + name)
            names.append(name)
        ck(len(names) == len(set(names)) >= 32, "physical mutation count")
        print("Physical source mutations killed:", len(names))
        print(" ".join(names))


if __name__ == "__main__":
    try:
        run()
        if sys.argv[1:] == ["--mutations"]:
            mutate_self()
        else:
            ck(not sys.argv[1:], "unknown arguments")
    except ValueError as err:
        print("REJECT:", err)
        sys.exit(2)
