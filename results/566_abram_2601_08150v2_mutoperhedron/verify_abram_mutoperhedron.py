"""Exact checks for the upper-lane realization of mutoperhedra."""
import hashlib
import itertools
import math
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
C = itertools.combinations


def need(ok, why):
    if not ok:
        raise ValueError(why)


def bits(m, n):
    return tuple((m >> j) & 1 for j in range(n))


def switches(b):
    return tuple(int(x != y) for x, y in zip(b, b[1:]))


def height(b):
    t = switches(b)
    n = len(t)
    base = 4 ** (n - 1)
    correction = sum(4 ** (n - 1 - j + i) * t[i] * t[j] for i, j in C(range(n), 2))
    return base * sum(t) - correction


def arcs(b):
    starts = [0] + [i for i in range(1, len(b)) if b[i] != b[i - 1]] + [len(b)]
    return tuple((i, j, b[i]) for i, j in zip(starts, starts[1:]))


def cross(x, y):
    for i, j, s in x:
        for k, l, t in y:
            if s == t and (i < k <= j < l or k < i <= l < j):
                return True
    return False


def interf(x, y):
    for ix, (a, i, s) in enumerate(x):
        for iy, (aa, ii, ss) in enumerate(y):
            if i != ii or s != ss or a >= aa:
                continue
            ix1, iy1 = ix + 1, iy + 1
            while ix1 < len(x) and iy1 < len(y) and x[ix1] == y[iy1]:
                ix1 += 1
                iy1 += 1
            if ix1 < len(x) and iy1 < len(y):
                u, v, sig = x[ix1]
                w, z, tau = y[iy1]
                if u == w and sig == tau and v < z:
                    return True
    return False


def witnesses(a, b):
    d = [i for i in range(len(a)) if a[i] != b[i]]
    for i, j in zip(d, d[1:]):
        if j == i + 1:
            if a[i] != a[j]:
                yield i, j
        elif (a[i] != a[i + 1]) != (a[j - 1] != a[j]):
            yield i, j


def graph(n, strict):
    names = range(1, (1 << n) - 1)
    words = {m: bits(m, n) for m in names}
    routes = {m: arcs(words[m]) for m in names}
    neighbors = {m: set() for m in names}
    counts = [0, 0]
    for m, k in C(names, 2):
        a, b = words[m], words[k]
        p, q = routes[m], routes[k]
        bad = cross(p, q) or interf(p, q) or interf(q, p)
        wit = list(witnesses(a, b))
        need(bad == bool(wit), "independent compatibility tests")
        if not bad:
            neighbors[m].add(k)
            neighbors[k].add(m)
        if strict:
            for i, j in wit:
                cut = i + 1
                aa, bb = a[:cut] + b[cut:], b[:cut] + a[cut:]
                need(height(a) + height(b) > height(aa) + height(bb), "exchange not strict")
                counts[int(j > i + 1)] += 1
    return neighbors, counts


def all_faces(g):
    faces = []

    def grow(prefix, rest):
        faces.append(prefix)
        for j, m in enumerate(rest):
            grow(prefix + (m,), [k for k in rest[j + 1:] if k in g[m]])

    grow((), sorted(g))
    return faces


def determinant(a):
    if not a:
        return 1
    if len(a) == 1:
        return a[0][0]
    if len(a) == 2:
        return a[0][0] * a[1][1] - a[0][1] * a[1][0]
    return sum((-1) ** i * t * determinant([r[:i] + r[i + 1:] for r in a[1:]])
               for i, t in enumerate(a[0]) if t)


def point(rows, rhs):
    d = determinant(rows)
    if not d:
        return None
    nums = []
    for j in range(len(rhs)):
        mat = [r[:j] + (v,) + r[j + 1:] for r, v in zip(rows, rhs)]
        nums.append(determinant(mat))
    if d < 0:
        nums, d = [-x for x in nums], -d
    return tuple(nums), d


def vertices(n, vals, total, bases):
    masks = range(1, (1 << n) - 1)
    packed = {}
    for m in masks:
        b = bits(m, n)
        packed[m] = (tuple(v - b[-1] for v in b[:-1]), vals[m] - total * b[-1])
    out = {}
    for base in bases:
        rows, rhs = zip(*(packed[m] for m in base))
        v = point(rows, rhs)
        if v is None:
            continue
        x, den = v
        tight = []
        for m in masks:
            row, t = packed[m]
            slack = den * t - sum(a * u for a, u in zip(row, x))
            if slack < 0:
                break
            if slack == 0:
                tight.append(m)
        else:
            need(len(tight) == n - 1, "nonsimple vertex")
            num = x + (den * total - sum(x),)
            g = math.gcd(den, *num)
            out[tuple(tight)] = (tuple(a // g for a in num), den // g)
    return out


def edge_graph(bases, masks):
    g = {m: set() for m in masks}
    for v in bases:
        for a, b in C(v, 2):
            g[a].add(b)
            g[b].add(a)
    return g


def isomorphism(g, h):
    order = sorted(g, key=lambda m: (sum(len(t) == len(g[m]) for t in h.values()), m))
    result = {}

    def visit(k):
        if k == len(order):
            return True
        a = order[k]
        for b in h:
            if len(g[a]) != len(h[b]) or b in result.values():
                continue
            if any((u in g[a]) != (v in h[b]) for u, v in result.items()):
                continue
            result[a] = b
            if visit(k + 1):
                return True
            del result[a]
        return False

    need(visit(0), "no incidence isomorphism")
    return result


PUBLISHED = """
6 12 6 2;11 1 7 7;11 7 1 7;11 7 6 2;11 6 1 8;11 1 6 8;
11 6 7 2;7 11 1 7;2 12 6 6;2 6 12 6;6 12 2 6;6 6 12 2;
2 12 7 5;5 12 7 2;2 7 12 5;5 7 12 2;7 1 11 7;6 2 12 6;
7 1 7 11;2 6 7 11;2 7 6 11;7 7 1 11;8 6 1 11;8 1 6 11
"""


def example(g, cones):
    vals = (0, 11, 12, 18, 12, 18, 19, 24, 11, 19, 18, 25, 18, 25, 24, 26)
    v = vertices(4, vals, 26, C(sorted(g), 3))
    expected = {(tuple(map(int, t.split())), 1) for t in PUBLISHED.split(";")}
    need(set(v.values()) == expected and len(v) == 24, "published vertex table")
    iso = isomorphism(g, edge_graph(v, g))
    need({tuple(sorted(iso[a] for a in face)) for face in cones} == set(v), "full incidence isomorphism")
    return tuple(iso[a] for a in sorted(g))


def run(fast=False, dump=False):
    need(determinant([(3,)]) == 3, "signed one-dimensional determinant")
    touching = ((0, 1, 1),), ((1, 2, 1),)
    need(cross(*touching) and cross(*reversed(touching)), "same-sign touching arcs cross")
    need(not cross(touching[0], ((1, 2, 0),)), "opposite signs cannot cross")
    standard = {2: (2, 1), 3: (6, 6, 1), 4: (24, 36, 14, 1), 5: (120, 240, 150, 30, 1)}
    # Fixed hand-evaluated interaction weights, at lag one, two and three.
    need([height(bits(1, 2)), height(bits(2, 3)), height(bits(2, 4))] == [1, 7, 28], "weights")
    need(height((0, 1, 1, 0)) == 31 and height((0, 1, 1, 1, 0)) == 127, "long lags")
    for n, fv in standard.items():
        g, cnt = graph(n, True)
        f = all_faces(g)
        actual = tuple(sum(len(t) == k for t in f) for k in reversed(range(n)))
        need(max(map(len, f)) == n - 1 and actual == fv, "face counts")
        top = sorted(t for t in f if len(t) == n - 1)
        z = {m: height(bits(m, n)) for m in g}
        bases = top if fast else C(sorted(g), n - 1)
        vs = vertices(n, z, 0, bases)
        need(set(top) == set(vs) and len(set(vs.values())) == len(vs), "all clipped vertices")
        need(all(d == 1 for _, d in vs.values()), "scaled coordinates integral")
        incid = "\n".join(" ".join(map(str, v)) for v in top) + "\n"
        print("c", n - 1, "f", fv, "exchanges", cnt, "incidence", hashlib.sha256(incid.encode()).hexdigest())
        if dump and n == 5:
            print(incid, end="")
        if n == 4:
            print("example facet map (ascending bit masks)", example(g, top))
    if not fast:
        for n in (6, 7):
            _, cnt = graph(n, True)
            print("extra words", n, "exchanges", cnt)

MUTATIONS = [
    ("(m >> j) & 1", "(m >> (j + 1)) & 1"),
    ("int(x != y)", "int(x == y)"),
    ("base = 4 ** (n - 1)", "base = 5 ** (n - 1)"),
    ("4 ** (n - 1 - j + i)", "3 ** (n - 1 - j + i)"),
    ("base * sum(t) - correction", "base * sum(t) + correction"),
    ("b[i] != b[i - 1]", "b[i] == b[i - 1]"),
    ("if s == t and (", "if s != t and ("),
    ("i < k <= j < l", "i < k < j < l"),
    ("k < i <= l < j", "k < i < l < j"),
    ("s != ss or a >= aa", "s == ss or a >= aa"),
    ("or a >= aa:", "or a <= aa:"),
    ("and sig == tau and v < z", "and sig == tau and v > z"),
    ("if a[i] != b[i]]", "if a[i] == b[i]]"),
    ("if j == i + 1:", "if j == i + 2:"),
    ("if a[i] != a[j]:", "if a[i] == a[j]:"),
    ("!= (a[j - 1] != a[j]):", "== (a[j - 1] != a[j]):"),
    ("cross(p, q) or interf(p, q)", "cross(p, q) and interf(p, q)"),
    ("or interf(q, p)", "and interf(q, p)"),
    ("cut = i + 1", "cut = i"),
    ("if k in g[m]", "if k not in g[m]"),
    ("return a[0][0]\n", "return -a[0][0]\n"),
    ("a[0][0] * a[1][1] - a[0][1]", "a[0][0] * a[1][1] + a[0][1]"),
    ("(-1) ** i * t", "1 ** i * t"),
    ("if d < 0:", "if d > 0:"),
    ("for a, u in zip(row, x)", "for a, u in zip(row, x[::-1])"),
    ("den * t - sum(", "den * t + sum("),
    ("if slack < 0:", "if slack <= 0:"),
    ("den * total - sum(x)", "den * total + sum(x)"),
    ("v - b[-1] for v", "v + b[-1] for v"),
    ("total * b[-1])", "total * b[0])"),
    ("(0, 11, 12, 18, 12, 18", "(0, 10, 12, 18, 12, 18"),
    ("vals, 26, C(", "vals, 27, C("),
]


def mutate():
    text = Path(__file__).read_bytes().decode("ascii")
    left, tail = text.split("\nMUTATIONS = [", 1)
    ok = []
    with tempfile.TemporaryDirectory() as tmp:
        for j, (old, new) in enumerate(MUTATIONS):
            need(old != new and left.count(old) == 1, "ambiguous physical mutant %d" % j)
            body = left.replace(old, new) + "\nMUTATIONS = [" + tail
            need(sum(x != y for x, y in zip(text.splitlines(), body.splitlines())) == 1, "one line")
            compile(body, "mutant", "exec")
            path = Path(tmp, "mut%02d.py" % j)
            path.write_bytes(body.encode("ascii"))
            res = subprocess.run([sys.executable, "-B", "-S", str(path), "--quick"],
                                 capture_output=True, timeout=30, check=False)
            need(res.returncode == 2 and not res.stderr, "survived or abnormal mutant %d" % j)
            ok.append(j)
    print("physical mathematical mutants rejected", len(ok), "of", len(MUTATIONS))


def main():
    args = sys.argv[1:]
    if args == ["--mutate"]:
        mutate()
        return
    need(args in ([], ["--quick"], ["--incidence"]), "unsupported mode")
    run(args == ["--quick"], args == ["--incidence"])


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        print("REJECT", exc)
        sys.exit(2)

