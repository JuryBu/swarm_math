"""Exact finite checks for the cup quotient and its Segre section module."""
import itertools
import math
import os
import subprocess
import sys
import tempfile
from collections import defaultdict
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def need(ok, name):
    if not ok:
        raise Mismatch(name)


def choose(n, j):
    return math.comb(n, j) if 0 <= j <= n else 0


@lru_cache(None)
def words(n, d):
    if d < 0:
        return ()
    return tuple(itertools.combinations_with_replacement(range(n), d))


def insert(word, symbol):
    return tuple(sorted(word + (symbol,)))


def clean(col, p):
    if p:
        return {k: v % p for k, v in col.items() if v % p}
    return {k: v for k, v in col.items() if v}


def rank(columns, p):
    pivots = {}
    for col in columns:
        col = clean(col, p)
        while col:
            first = min(col)
            if first not in pivots:
                pivots[first] = col
                break
            prev = pivots[first]
            a, b = prev[first], col[first]
            col = clean({i: a * col.get(i, 0) - b * prev.get(i, 0) for i in col.keys() | prev.keys()}, p)
            if not p and col:
                g = math.gcd(*col.values())
                col = {i: v // g for i, v in col.items()}
    return len(pivots)


def delta(simplex):
    for i, v in enumerate(simplex):
        sign = (-1) ** i  # alt: sign = 1
        face = simplex[:i] + simplex[i + 1:]
        yield sign, v, face


def chain(n, degree, p):
    dims, ranks = [], [0]
    for j in range(min(n, degree) + 1):
        cols = []
        basis = [(a, b) for a in itertools.combinations(range(n), j) for b in words(n, degree - j)]
        dims.append(len(basis))
        if j == 0:
            continue
        for a, b in basis:
            col = {}
            twice = defaultdict(int)
            for c, v, face in delta(a):
                key = (face, insert(b, v))
                col[key] = c  # alt: col[key] = 0
                for d, w, small in delta(face):
                    twice[small, insert(key[1], w)] += c * d
            need(not clean(twice, p), "boundary-square")
            cols.append(col)
        ranks.append(rank(cols, p))
    ranks.append(0)
    for i, size in enumerate(dims):
        need(size == ranks[i] + ranks[i + 1], "Koszul-exactness")


def diagonals(n, p):
    pairs = list(itertools.combinations(range(n), 2))
    cols, center, squares = [], [], []
    r = n - 1
    for i, j in pairs:
        row = {i: 1, j: -1}  # alt: row = {i: 1, j: 1}
        col = {(a, b): x * y for a, x in row.items() for b, y in row.items()}
        cols.append(col)
        for a in range(n):
            need(sum(col.get((b, a), 0) for b in range(n)) == 0, "left-center")
            need(sum(col.get((a, b), 0) for b in range(n)) == 0, "right-center")
        cent = {(a, b): z for (a, b), z in col.items() if a < r and b < r}
        center.append(cent)
        sq = defaultdict(int)
        for (a, b), z in cent.items():
            sq[tuple(sorted((a, b)))] += z  # alt: sq[tuple(sorted((a, b)))] += 2 * z
        squares.append(sq)
    basis = []
    for i, j in words(r, 2):
        h = {(i, j): 1}
        if i != j:  # alt: if i == j:
            h[j, i] = 1  # alt: h[j, i] = -1
        basis.append(h)
    need(rank(cols, p) == len(pairs), "Gysin-injectivity")
    need(rank(center + basis, p) == len(pairs) == rank(basis, p), "divided-square-basis")
    need(rank(squares, p) == (r if p == 2 else len(pairs)), "ordinary-square-rank")


def project(v, w, r):
    a, i = divmod(v, r + 1)
    b, j = divmod(w, r + 1)
    if i == r or j == r or a == b:  # alt: if i == r or j == r or a != b:
        return 0, ()
    return b - a, tuple(sorted((i, j)))  # alt: return 2 * (b - a), tuple(sorted((i, j)))


def projected(r, d, p):
    n = 2 * (r + 1)
    cols = []
    degree = tuple(words(n, d))
    base = [(g, mon) for g in words(r, 2) for mon in degree]
    for tri in itertools.combinations(range(n), 3):
        for mon in words(n, d - 1):
            col = defaultdict(int)
            for sign, v, (w, u) in delta(tri):
                coef, g = project(w, u, r)
                if coef:
                    col[g, insert(mon, v)] += sign * coef
            cols.append(col)
    b = rank(cols, p)
    need(len(base) - b == hilb(r + 1, d), "projected-cokernel")
    central = [{(g, mon): 1} for g, mon in base if r in mon or 2 * r + 1 in mon]
    need(rank(cols + central, p) == b, "central-killing")
    for c in cols:
        out = defaultdict(int)
        for (g, mon), val in c.items():
            if r in mon or 2 * r + 1 in mon:
                continue
            compact = tuple(v if v < r else v - 1 for v in mon)
            out[weight(g, compact, r)] += val
        need(not clean(out, p), "map-kills-syzygies")
    for i, j in words(r, 2):
        need(project(i, r + 1 + j, r) == (1, (i, j)), "integral-projection")
        need(project(r + 1 + j, i, r) == (-1, (i, j)), "alternating-map")
        need(project(i, j, r)[0] == 0, "same-row")
        need(project(r, r + 1 + j, r)[0] == 0, "diagonal-variable")


def weight(g, mon, r):
    a = sum(v < r for v in mon)  # alt: a = sum(v <= r for v in mon)
    labels = tuple(sorted(g + tuple(v % r for v in mon)))  # alt: labels = tuple(sorted(g + (0,) * len(mon)))
    return a, labels


def fibres(r, d):
    base = [(g, mu) for g in words(r, 2) for mu in words(2 * r, d)]
    parent = {k: k for k in base}

    def root(k):
        while k != parent[k]:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    for state in base:
        g, mu = state
        for at, var in enumerate(mu):
            color, label = divmod(var, r)
            for t in (0, 1):
                other = g[1 - t]  # alt: other = g[t]
                newg = tuple(sorted((other, label)))  # alt: newg = tuple(sorted((other, g[t])))
                newvar = color * r + g[t]  # alt: newvar = (1 - color) * r + g[t]
                newmu = insert(mu[:at] + mu[at + 1:], newvar)
                out = newg, newmu
                need(weight(*state, r) == weight(*out, r), "exchange-weight")
                parent[root(state)] = root(out)
    groups = defaultdict(set)
    for g, mu in base:
        groups[weight(g, mu, r)].add(root((g, mu)))
    need(all(len(z) == 1 for z in groups.values()), "fibre-connectivity")
    target = {(a, col) for a in range(d + 1) for col in words(r, d + 2)}
    need(groups.keys() == target, "section-surjection")
    need(len(target) == hilb(r + 1, d), "section-dimension")
    return len(base), len(target)


def binomial_ideal(r, d):
    domain = words(2 * r, d)
    lookup = {mu: i for i, mu in enumerate(domain)}
    cols = []
    for i, j in itertools.combinations(range(r), 2):
        for mu in words(2 * r, d - 2):
            a = insert(insert(mu, i), r + j)  # alt: a = insert(insert(mu, i), r + i)
            b = insert(insert(mu, j), r + i)
            need(weight((), a, r) == weight((), b, r), "minor-in-kernel")
            cols.append({lookup[a]: 1, lookup[b]: -1})
    images = {weight((), mu, r) for mu in domain}
    difference = len(domain) - len(images)  # alt: difference = len(domain) + len(images)
    for p in (0, 2, 3, 5):
        need(rank(cols, p) == difference, "Segre-ideal")
    return difference


def products(r, d, h):
    section = {(a, mon) for a in range(d + 1) for mon in words(r, d)}
    symbolic = {(a, mon) for a, mon in section if a >= h}  # alt: symbolic = {(a, m) for a, m in section if a > h}
    ordinary = set()
    for f in words(r, h):
        for b in range(d - h + 1):
            for g in words(r, d - h):
                ordinary.add((h + b, tuple(sorted(f + g))))  # alt: ordinary.add((b, tuple(sorted(f + g))))
    need(ordinary == symbolic, "primary-powers")
    if h == 2 and d >= 2:
        need(len(ordinary) == hilb(r + 1, d - 2), "symbolic-square-shift")
    return len(symbolic)


def linpair(x, y, h, k, r):
    """Two decomposable inputs; row determinant times column product."""
    det = x[0] * y[1] - x[1] * y[0]  # alt: det = x[0] * y[1] + x[1] * y[0]
    images = {}
    for i, j in words(r, 2):
        coeff = h[i] * k[j]  # alt: coeff = h[i] * k[i]
        if i != j:
            coeff += h[j] * k[i]  # alt: coeff -= h[j] * k[i]
        images[i, j] = det * coeff
    return images


def natural(p):
    x, y, h, k = (2, 3), (1, 1), (1, -2, 3), (2, 1, -1)
    am = ((1, 1), (1, 0))
    bm = ((1, 0, 1), (0, 1, 1), (0, 0, 1))

    def act(mat, u):
        return [sum(a * b for a, b in zip(row, u)) for row in mat]

    lhs = linpair(act(am, x), act(am, y), act(bm, h), act(bm, k), 3)
    coeff = linpair(x, y, h, k, 3)
    rhs = defaultdict(int)
    for (i, j), val in coeff.items():
        for a, b in itertools.product(range(3), repeat=2):
            rhs[tuple(sorted((a, b)))] -= val * bm[a][i] * bm[b][j]
    need(clean(lhs, p) == clean(rhs, p), "equivariance")
    v, w = (1, 0), (0, 1)
    need(linpair(v, w, (1, 2), (3, 4), 2) == {(0, 0): 3, (0, 1): 10, (1, 1): 8}, "mixed-cup")


def hilb(n, d):
    return (d + 1) * choose(d + n, n - 2)  # alt: return (d + 1) * choose(d + n, n - 1)


def numerator(n, i):
    return (-1) ** i * choose(n, i + 2)  # alt: return (-1) ** i * choose(n, i + 1)


def betti(n, i):
    first = choose(2 * n, i + 2)  # alt: first = choose(2 * n - 1, i + 2)
    second = choose(n, i + 2)  # alt: second = choose(n, i + 1)
    third = n * choose(n, i + 1)  # alt: third = (n - 1) * choose(n, i + 1)
    return first - second - third  # alt: return first + second - third


def h0(m, d):
    return choose(d + m, m) if d >= 0 else 0  # alt: return choose(d + m, m) if d > 0 else 0


def htop(m, d):
    return choose(-d - 1, m) if d <= -m - 1 else 0  # alt: return choose(-d - 1, m) if d < -m - 1 else 0


def homology(n):
    m = n - 2
    if m:
        grades = []
        for d in range(-3 * n, n):
            term = htop(1, d) * h0(m, d + 2)  # alt: term = htop(1, d) * h0(m, d + 1)
            if term:
                grades.append((2, d))
            other = h0(1, d) * htop(m, d + 2)  # alt: other = h0(1, d) * h0(m, d + 2)
            need(other == 0, "mixed-vanishing")
            top = htop(1, d) * htop(m, d + 2)  # alt: top = htop(1, d) * htop(m, d)
            if top:
                grades.append((n, d))
        need((2, -2) in grades and (n, -n - 1) in grades, "cohomology-witness")
        need(max(d for j, d in grades if j == n) == -n - 1, "top-end")
        need(min(j for j, d in grades) == 2 and max(j + d for j, d in grades) == 0, "depth-regularity")
    for d in range(2 * n + 3):
        via_series = sum(numerator(n, i) * choose(d - i + n - 1, n - 1) for i in range(min(d, n - 2) + 1))
        need(via_series == hilb(n, d), "Hilbert-series")
        via_resolution = sum((-1) ** i * betti(n, i) * choose(d - i + 2 * n - 1, 2 * n - 1)
                             for i in range(min(d, 2 * n - 2) + 1))
        need(via_resolution == via_series, "Betti-series")
    need(betti(n, 2 * n - 2) == 1 and betti(n, 2 * n - 1) == 0, "resolution-length")


def ce():
    cup = {(0, 1): (1, 0), (0, 3): (0, 1), (1, 2): (0, -1)}
    rows = []
    for tri in itertools.combinations(range(4), 3):
        row = {}
        for sign, v, pair in delta(tri):
            for j, c in enumerate(cup.get(pair, (0, 0))):
                if c:
                    row[v, j] = sign * c  # alt: row[v, j] = c
        rows.append(row)
    expected = [{(0, 1): -1, (2, 0): 1}, {(1, 1): -1, (3, 0): 1},
                {(2, 1): -1}, {(3, 1): -1}]
    need(rows == expected, "CE-presentation")
    for p in (0, 2, 3, 5):
        image = {(2, 0): 1}  # alt: image = {(2, 1): 1}
        need(rank(rows + [image], p) == 5, "nonzero-nilpotent-action")
        for gen in (0, 1):
            multiples = [{(insert((v,), w), j): c for (v, j), c in row.items()}
                         for row in rows for w in range(4)]
            square = {((2, 2), gen): 1}  # alt: square = {((0, 0), gen): 1}
            need(rank(multiples + [square], p) == rank(multiples, p), "square-annihilation")


def section_tor(n, degree, p):
    r = n - 1
    dims, ranks = [], [0]
    for j in range(min(2 * n, degree) + 1):
        d = degree - j
        cols = []
        for face in itertools.combinations(range(2 * n), j):
            for mon in words(r, d + 2):
                for a in range(d + 1):
                    col = {}
                    for sign, v, sub in delta(face):
                        row, i = divmod(v, n)
                        if i == r:
                            continue
                        target = sub, insert(mon, i), a + int(row == 0)
                        col[target] = sign
                    cols.append(col)
        dims.append(len(cols))
        if j:
            ranks.append(rank(cols, p))
    ranks.append(0)
    for j, dim in enumerate(dims):
        hom = dim - ranks[j] - ranks[j + 1]
        need(hom == (betti(n, j) if j == degree else 0), "actual-Tor")


def suite():
    for p in (0, 2, 3, 5):
        for n in (2, 3, 4):
            diagonals(n, p)
        for d in (1, 2, 3, 4):
            chain(4, d, p)
        natural(p)
        for r, d in ((1, 1), (2, 1), (2, 2), (2, 3), (3, 1), (3, 2)):
            projected(r, d, p)
    ct = [0, 0]
    for r, ds in ((1, (0, 10)), (2, (0, 1, 2, 3, 10, 12)), (3, (1, 2, 4)), (4, (2,))):
        for d in ds:
            a, b = fibres(r, d)
            ct[0] += a
            ct[1] += b
    for r in (1, 2, 3):
        for d in range(5):
            binomial_ideal(r, d)
            for h in range(1, 5):
                products(r, d, h)
    for n in range(2, 12):
        homology(n)
    ce()
    for p in (0, 2, 3, 5):
        for n in (2, 3):
            for d in range(5):
                section_tor(n, d, p)
    return ct


def mutate():
    with open(__file__, encoding="ascii") as src:
        lines = src.readlines()
    marker = "  # " + "alt: "
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags.extend(["-O"] * sys.flags.optimize)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "verification.py")
        for idx, line in enumerate(lines):
            if marker not in line:
                continue
            orig, repl = line.rstrip("\n").split(marker)
            new = orig[:len(orig) - len(orig.lstrip())] + repl + "\n"
            with open(path, "w", encoding="ascii", newline="\n") as dest:
                dest.writelines(lines[:idx] + [new] + lines[idx + 1:])
            modes = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
            args = [sys.executable] + flags + [path, "--child"] + [str(int(s)) for s in modes]
            proc = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            need(proc.returncode == 71 and not proc.stderr and proc.stdout.startswith(b"inequality: "),
                 "survived-or-crashed-line-" + str(idx + 1))
            killed += 1
            print("mutation", killed, proc.stdout.decode("ascii").strip())
    need(killed >= 30, "mutation-count")
    print("physical mathematical mutations killed:", killed)


def main():
    argv = sys.argv[1:]
    try:
        if argv[:1] == ["--child"]:
            actual = tuple(int(s) for s in (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
            if actual != tuple(map(int, argv[1:])):
                return 90
        elif argv not in ([], ["--mutations"]):
            return 2
        ct = suite()
        if argv == ["--mutations"]:
            mutate()
        elif not argv:
            print("Q,F2,F3,F5: diagonal cup; Koszul exactness; projected ranks; central variables; naturality")
            print("section-word nodes and weights:", *ct)
            print("Segre minors, primary powers, Hilbert series, Betti numbers and CE counterexample: OK")
    except Mismatch as exc:
        print("inequality:", exc)
        return 71
    return 0


if __name__ == "__main__":
    sys.exit(main())
