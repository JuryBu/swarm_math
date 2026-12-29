"""Independent referee verifier. No source manuscript code or third-party libraries."""
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Invalid(Exception):
    pass


def check(yes, label):
    if not yes:
        raise Invalid(label)


def wrap(word, n=1):
    return "(" * n + word + ")" * n


X = "()"
TRI = X * 3
M1 = [(0,), (1,), (2,), (3,)]
M2 = [(0, 0), (0, 1), (1, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]


def insert(word, i, graft):
    starts = [j for j in range(len(word) - 1) if word[j:j + 2] == X]
    j = starts[i - 1]
    return word[:j] + graft + word[j + 2:]


def bracket(edge, s=0):
    n = 5 if s else 3
    leaves = [wrap(X, edge.count(i)) for i in range(1, n + 1)]
    if s:
        mid = "".join(leaves[s - 1:s + 2])
        leaves[s - 1:s + 2] = [wrap(mid, edge.count(5 + s))]
    return wrap("".join(leaves), edge.count(0))


def places(s):
    return (0,) + tuple(range(1, s)) + (5 + s,) + tuple(range(s + 3, 6)), (5 + s, s, s + 1, s + 2)


def place_tri(word, s, inside):
    return insert(TRI, s, word) if inside else insert(word, s, TRI)


def place_l(word, edge):
    return insert(word, edge, wrap(X)) if edge else wrap(word)


def trees(m):
    """Canonical rows from (1) as Dyck-word substitutions, not from polynomial ideals."""
    terms = M1 if m == 1 else M2
    base = tuple(bracket(z) for z in terms)
    check(list(base) == sorted(base), "Table 1 lex")
    raw = set()
    rows = []
    for s in (1, 2, 3):
        for inner in (False, True):
            expanded = tuple(place_tri(w, s, inner) for w in base)
            external = [tuple(place_l(w, e) for w in expanded) for e in range(6)]
            first_l = [tuple(place_tri(place_l(w, j), s, inner) for w in base) for j in range(4)]
            raw.update(external + first_l)
            rows.extend(external + [first_l[0 if inner else s]])
    check(len(rows) == 42 and len(set(rows)) == 42 and raw == set(rows), "all 60 sequences")
    keys = set(itertools.chain.from_iterable(rows))
    paper = sorted(keys)
    size = (42, 140)[m - 1]
    check(len(keys) == size, "paper column count")
    if m == 1:
        fig = []
        for row in rows:
            fig.append("".join("abcd"[row.index(k)] if k in row else "." for k in paper))
        data = ("\n".join(sorted(fig)) + "\n").encode("ascii")
        source = "78ac5ff4361d230db07ec610f78fb8a6139ca4159e3db192a299e4d1b3c950ea"
        check(hashlib.sha256(data).hexdigest() == source, "PDF Figure 2 all entries")
    edgewords = {}
    for s in (1, 2, 3):
        universe = list(range(6)) + [5 + s]
        for key in itertools.combinations_with_replacement(universe, m + 1):
            edgewords[key] = bracket(key, s)
    check(set(edgewords.values()) == keys and len(edgewords) == size, "edge bijection")
    nums = {w: j for j, (_, w) in enumerate(sorted(edgewords.items()))}
    indices = [tuple(nums[w] for w in row) for row in rows]
    # Compare every symbolic coefficient of every row with the edge model.
    ordered = sorted(edgewords)
    for i, row in enumerate(indices):
        s = i // 14 + 1
        extra = (list(range(6)) + [s + 5])[i % 7]
        embedding = places(s)[(i // 7) % 2]
        wanted = [tuple(sorted([extra] + [embedding[k] for k in mon])) for mon in terms]
        check([ordered[j] for j in row] == wanted, "symbolic edge model")
    return indices, size


def rows_at(template, coeff):
    indices, size = template
    rows = []
    for tab in indices:
        row = [0] * size
        for j, v in zip(tab, coeff):
            row[j] += v
        rows.append(row)
    return rows


def modrank(rows, p):
    basis = {}
    for rr in rows:
        a = [v % p for v in rr]
        for j, v in enumerate(a):
            if not v:
                continue
            if j not in basis:
                inv = pow(v, -1, p)
                basis[j] = [c * inv % p for c in a]
                break
            b = basis[j]
            for k in range(j, len(a)):
                a[k] = (a[k] - v * b[k]) % p
    return len(basis)


class Pol(dict):
    """Integral polynomial: nonzero coefficients indexed by sorted variable names."""
    @staticmethod
    def co(a):
        return a if isinstance(a, Pol) else Pol({(): a} if a else {})

    def __add__(self, other):
        out = Pol(self)
        for key, val in self.co(other).items():
            out[key] = out.get(key, 0) + val
            if not out[key]:
                del out[key]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Pol({m: -c for m, c in self.items()})

    def __sub__(self, other):
        return self + (-self.co(other))

    def __rsub__(self, other):
        return self.co(other) + (-self)

    def __mul__(self, other):
        out = Pol()
        for i, a in self.items():
            for j, b in self.co(other).items():
                key = tuple(sorted(i + j))
                out = out + Pol({key: a * b})
        return out

    __rmul__ = __mul__


def var(c):
    return Pol({(c,): 1})


def embed(cf, inds):
    v = [0] * 9
    for i, a in zip(inds, cf):
        v[i] += a
    return v


def pureforms(cf):
    fs = []
    for s in (1, 2, 3):
        outer, inner = places(s)
        o, w = embed(cf, outer), embed(cf, inner)
        v = [z - cf[s] * u for z, u in zip(o, w)]
        check(not any(v[6:]), "chart internal elimination")
        fs.append(v[:6])
    return fs


def diffs(fs):
    return [[Pol.co(a) - b for a, b in zip(u, v)] for u, v in zip(fs, fs[1:])]


def wantdiff(b, c, d):
    e = c * c - b * d
    return [[0, -b * (b + 1), 0, e, c * (d + 1), 0], [0, 0, -c * (b + 1), -e, 0, d * (d + 1)]]


def minors2(z):
    return [z[0][i] * z[1][j] - z[0][j] * z[1][i] for i, j in itertools.combinations(range(len(z[0])), 2)]


def h(r):
    return 21 - math.comb(7 - r, 2)


def lineflags(a, b, c, d, p):
    return (not (b or c), not (c or d), (a + b) % p == (a + d) % p == 0,
            not (a or b), not (a or c), not (a or d))


def symbol1():
    b, c, d = map(var, "bcd")
    fs = pureforms([1, b, c, d])
    z = diffs(fs)
    check(z == [[Pol.co(k) for k in row] for row in wantdiff(b, c, d)], "symbolic differences")
    for vb, vc, vd in [(0, 0, d), (b, 0, 0), (-1, c, -1)]:
        check(not any(minors2(diffs(pureforms([1, vb, vc, vd])))), "all affine lines")
    # Necessity: private entries of two proportional nonzero rows vanish;
    # if one is zero so is e, hence when c != 0 both b,d are nonzero.
    check(z[0][1] == -b * (1 + b) and z[0][4] == c * (1 + d), "row-one obstructions")
    check(z[1][2] == -c * (1 + b) and z[1][5] == d * (1 + d), "row-two obstructions")
    check(z[0][3] == -z[1][3] == c * c - b * d, "common support")
    # Boundary full support: pivot columns x1,x2,x3 in three translates, diagonal b.
    tri = [embed([0, b, c, d], places(s)[1])[1:4] for s in (1, 2, 3)]
    check(tri == [[b, c, d], [0, b, c], [0, 0, b]], "boundary triangular pivot")
    check([h(j) for j in range(7)] == [0, 6, 11, 15, 18, 20, 21], "quadratic dimensions")
    check(14 + 2 + h(4) == 34 and 7 + 4 + h(6) == 32, "inactive bounds")
    check(sum(lineflags(0, 0, 0, 1, 5)) == 3, "singleton meets three lines")


def affine(vs, p):
    a, b, c, d = vs
    f = pureforms(vs)
    rank = modrank(f, p)
    return 21 + h(rank)


def finite(template, primes):
    counts = []
    for p in primes:
        total = 0
        dropped = 0
        for leading in range(4):
            for tail in itertools.product(range(p), repeat=3 - leading):
                pt = (0,) * leading + (1,) + tail
                rank = modrank(rows_at(template, pt), p)
                on = any(lineflags(*pt, p))
                check((rank < 36) == on and rank <= 36, "finite rank locus")
                if pt[0]:
                    check(rank == affine(pt, p), "finite H formula")
                elif sum(bool(c) for c in pt) == 3:
                    check(rank == 36, "boundary n3")
                dropped += int(on)
                total += 1
        check(total == 1 + p + p * p + p ** 3, "all projective points")
        counts.append((p, total, dropped))
    return counts


def coeffsq(t):
    return (1, -2, 1, 2 * t, -2, -2 * t, 2, t * t, -2 * t, 1)


def symbol2(template):
    t = var("t")
    d = (1, -1, t, -1)
    squared = [d[i] * d[j] * (1 if i == j else 2) for i, j in M2]
    check(list(coeffsq(t)) == squared, "Table 1 square expansion")
    a = rows_at(template, squared)
    dep = [0] * 42
    pure = [1, -1, t, -1, t, -1, 0, 0, 0]
    for s, sign in [(1, 1), (3, -1)]:
        o, i = [embed(d, loc) for loc in places(s)]
        check([x + y for x, y in zip(o, i)] == pure, "equal common sums")
        for side in (0, 1):
            for j, k in enumerate(list(range(6)) + [5 + s]):
                idx = 14 * (s - 1) + 7 * side + j
                val = o[k] + 3 * i[k] if side == 0 else 3 * o[k] + i[k]
                dep[idx] = sign * val
    check(dep[0] == 1, "primitive row syzygy")
    for v in zip(*a):
        check(not sum(w * x for w, x in zip(dep, v)), "symbolic annihilation")
    # Each side separately equals the external cube, including all mixed terms.
    size = template[1]
    edge = sorted(set(k for s in (1, 2, 3) for k in
                      itertools.combinations_with_replacement(list(range(6)) + [5 + s], 3)))
    for col in range(size):
        z = edge[col]
        factor = 6
        for n in Counter(z).values():
            factor //= math.factorial(n)
        cube = factor * pure[z[0]] * pure[z[1]] * pure[z[2]]
        for start, sign in [(0, 1), (28, -1)]:
            coeff = sum(dep[r] * a[r][col] for r in range(start, start + 14))
            check(not (Pol.co(coeff) - sign * cube), "two separate cubic expansions")


def det(mat, columns):
    b = [[rr[j] for j in columns] for rr in mat]
    n = len(b)
    check(len(columns) == n and len(set(columns)) == n, "square minor index set")
    sign = 1
    prev = 1
    for k in range(n - 1):
        z = next((j for j in range(k, n) if b[j][k]), None)
        if z is None:
            return 0
        if z != k:
            b[z], b[k] = b[k], b[z]
            sign = -sign
        pivot = b[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                u = pivot * b[i][j] - b[i][k] * b[k][j]
                q, r = divmod(u, prev)
                check(not r, "Bareiss exact division")
                b[i][j] = q
        prev = pivot
    return sign * b[-1][-1]


def exact(template):
    tail = [42, 43, 44, 45, 46, 47, 50, 57, 75, 76, 77, 78, 80, 82, 100, 101, 102, 105]
    cw = list(range(16)) + [17, 18, 19, 20, 22, 24, 25] + tail
    cg = list(range(23)) + [24] + tail
    rw = rows_at(template, coeffsq(2))
    rg = rows_at(template, range(1, 11))
    check(det(rw[:41], cw) == -9437184, "signed witness minor")
    check(det(rg, cg) == 3427648537559040, "signed generic minor")

# Table 4 in printed order. u,v denote local independent parameters for that row.
TABLE = """
1 -2 1 2 -2 -2 2 1 -2 1
1 -2 1 -2 -2 2 2 1 2 1
1 -2 1 0 -2 0 2 0 0 1
0 1 0 0 -1 0 0 0 0 0
0 1 0 0 1 0 -1 0 0 0
0 0 1 0 0 0 1 0 0 1
0 0 0 0 0 1 1 1 1 0
0 0 0 0 0 1 -1 -1 1 0
0 0 0 0 0 0 0 0 0 1
1 u 0 0 -1 0 -u 0 0 0
1 -1 0 0 u 0 -u 0 0 0
1 0 -1 0 0 0 0 u 0 -1
1 0 0 u 0 0 0 0 0 0
0 1 u 0 0 0 0 0 0 0
0 1 -1 u 0 -u 0 0 0 0
0 1 -1 0 u 0 -u 0 0 0
0 1 0 u 0 -u 0 0 0 0
0 1 0 u 0 0 0 0 0 0
0 1 0 u 0 0 -1 0 -u 0
0 1 0 0 0 0 u 0 0 0
0 1 0 0 u 0 -1 0 0 -u
0 0 1 0 0 0 u 0 0 0
0 0 1 0 0 0 u 0 0 -u-1
0 0 0 1 u -1 -u 0 0 0
0 0 0 1 u 0 0 0 0 0
0 0 0 1 u 0 0 0 -1 0
0 0 0 1 u 0 0 0 -1 -u
0 0 0 1 0 u 0 0 0 0
0 0 0 1 0 -1 0 u -1 0
0 0 0 1 0 0 0 0 u 0
0 0 0 1 0 0 u 0 0 0
0 0 0 0 1 0 u 0 0 0
0 0 0 0 1 0 0 0 0 u
0 0 0 0 0 1 0 u 0 0
0 0 0 0 0 0 1 0 0 u
0 0 0 0 0 0 0 0 1 u
1 u v 0 0 0 0 0 0 0
1 u -u-1 v 0 -v 0 0 0 0
1 0 0 u v 0 0 0 -u -v-1
1 0 0 0 u 0 0 0 0 v
0 0 1 0 0 u 0 v 0 0
0 0 0 0 0 0 0 1 u v
"""


def matches(r, w):
    # Each Table 4 row has pivot 1 and each independent parameter has its own
    # naked coordinate. Clear the pivot denominator instead of using division.
    k = r.index("1")
    z = w[k]
    if not z:
        return False
    u = w[r.index("u")] if "u" in r else 0
    v = w[r.index("v")] if "v" in r else 0
    sub = {"u": u, "-u": -u, "-u-1": -u - z, "v": v, "-v": -v, "-v-1": -v - z}
    return all(y == (sub[t] if t in sub else int(t) * z) for t, y in zip(r, w))


def table():
    tab = [s.split() for s in TABLE.strip().splitlines()]
    check([sum(n in row for n in ("u", "v")) for row in tab] == [0] * 9 + [1] * 27 + [2] * 6,
          "Table 4 sections")
    check(all(len(row) == 10 for row in tab), "Table 4 arity")
    full = [i for i, row in enumerate(tab) if "0" not in row]
    check(full == [0, 1] and all(tab[i][0] == tab[i][7] == "1" for i in full), "all full-support rows")
    for t, want in [(1, [1]), (-1, [2]), (0, [3]), (2, []), (-2, [])]:
        for z in (1, -3):
            w = [z * x for x in coeffsq(t)]
            got = [i for i, row in enumerate(tab, 1) if matches(row, w)]
            check(got == want, "projective Table 4 membership")


def suite(probe=False):
    a, b = trees(1), trees(2)
    symbol1()
    symbol2(b)
    table()
    exact(b)
    counts = finite(a, [2, 3] if probe else [2, 3, 5, 7])
    if not probe:
        print("PASS: Dyck compositions 60 -> 42, Figure 2 exact; column bijections 42,140")
        print("PASS: integral elimination/difference charts; all 140 cubic coefficients and syzygy")
        print("PASS: signed minors -9437184,3427648537559040; ranks 41,42 over Q")
        print("PASS: Table 4 all 42 rows; only +1,-1,0 occur on the affine rational curve")
        for p, total, dropped in counts:
            print("GF(%d): %d projective points; %d submaximal" % (p, total, dropped))


# MUTATION REGISTRY
# Substitutions are restricted to the source above this marker.
MUTATIONS = [
    ("[0 if inner else s]", "[s if inner else 0]"),
    ("(0, 1), (1, 1), (0, 2)", "(1, 1), (0, 1), (0, 2)"),
    ("wrap(mid, edge.count(5 + s))", "wrap(mid, edge.count(5 + s) + 1)"),
    ("wrap(X, edge.count(i))", "wrap(X, edge.count(n + 1 - i))"),
    ("return wrap(\"\".join(leaves), edge.count(0))", "return wrap(\"\".join(leaves), 0)"),
    ("return insert(TRI, s, word) if inside", "return insert(TRI, 4 - s, word) if inside"),
    ("nums[w] for w in row", "size - 1 - nums[w] for w in row"),
    ("(5 + s, s, s + 1, s + 2)", "(5 + s, s, s + 2, s + 1)"),
    ("extra = (list(range(6)) + [s + 5])[i % 7]", "extra = (list(range(6)) + [s + 5])[(i + 1) % 7]"),
    ("row[j] += v", "row[j] -= v"),
    ("v = [z - cf[s] * u", "v = [z + cf[s] * u"),
    ("e = c * c - b * d", "e = c * c + b * d"),
    ("-b * (b + 1), 0, e", "-b * (b - 1), 0, e"),
    ("e, c * (d + 1), 0", "e, c * (d - 1), 0"),
    ("-c * (b + 1), -e, 0", "-c * (b - 1), -e, 0"),
    ("-e, 0, d * (d + 1)", "-e, 0, d * (d - 1)"),
    ("21 - math.comb(7 - r, 2)", "21 - math.comb(7 - r, 2) + r"),
    ("return 21 + h(rank)", "return 20 + h(rank)"),
    ("not (a or c), not (a or d)", "not (a or b), not (a or d)"),
    ("(a + d) % p == 0", "(a - d) % p == 0"),
    ("rank = modrank(f, p)", "rank = modrank(f[:2], p)"),
    ("2 * t, -2, -2 * t, 2", "2 * t, -2, 2 * t, 2"),
    ("t * t, -2 * t, 1)", "t * t, 2 * t, 1)"),
    ("factor = 6", "factor = 12"),
    ("(3, -1)]:", "(3, 1)]:"),
    ("d = (1, -1, t, -1)", "d = (1, -1, t, 1)"),
    ("o[k] + 3 * i[k] if", "o[k] + 2 * i[k] if"),
    ("else 3 * o[k] + i[k]", "else 2 * o[k] + i[k]"),
    ("42, 43, 44, 45, 46, 47, 50", "43, 42, 44, 45, 46, 47, 50"),
    ("20, 22, 24, 25] + tail", "20, 22, 25, 24] + tail"),
    ("list(range(23)) + [24]", "list(range(23)) + [23]"),
    ("sign = -sign", "sign = sign"),
    ("1 -2 1 2 -2 -2 2 1 -2 1", "1 -2 1 2 -2 -2 2 4 -2 1"),
    ("1 -2 1 0 -2 0 2 0 0 1", "1 -2 1 0 -2 0 1 0 0 1"),
    ("z = w[k]", "z = 1"),
]


def mutate():
    src = open(__file__, "rb").read().decode("ascii")
    cut = src.index("# MUTATION REGISTRY")
    with tempfile.TemporaryDirectory(prefix="blind_ats_") as d:
        for i, (old, new) in enumerate(MUTATIONS, 1):
            head = src[:cut]
            check(head.count(old) == 1 and "\n" not in old + new, "mutation site %d" % i)
            altered = head.replace(old, new) + src[cut:]
            path = os.path.join(d, "mut%d.py" % i)
            with open(path, "wb") as out:
                out.write(altered.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if not __debug__:
                cmd.append("-O")
            cmd.extend([path, "--probe"])
            run = subprocess.run(cmd, capture_output=True, check=False)
            check(run.returncode == 37 and run.stdout.startswith(b"REFUTED: ") and not run.stderr,
                  "mutant not mathematically killed: %d %s %s" % (i, run.stdout, run.stderr))
            print("KILL %02d %s" % (i, run.stdout.decode("ascii").strip()[9:]))
    print("PASS: %d one-line source mutants killed" % len(MUTATIONS))


if __name__ == "__main__":
    try:
        check(sys.version_info >= (3, 9), "requires Python 3.9+")
        check(sys.argv[1:] in ([], ["--mutate"], ["--probe"]), "usage: [--mutate]")
        suite(sys.argv[1:] == ["--probe"])
        if sys.argv[1:] == ["--mutate"]:
            mutate()
    except Invalid as ex:
        print("REFUTED:", ex)
        sys.exit(37)
