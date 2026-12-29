"""Exact integral audit for the Veronese square of Dend; Python 3.9 stdlib."""
import re
import subprocess
import sys
import tarfile
import tempfile
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
# Signed one-based (outer label, slot, inner label), in published display order.
DATA = (
    (214, -432),
    (215, -532),
    (314, -433),
    (315, -533),
    (111, 112, -125),
    (321, 322, -335),
    (411, 412, -425),
    (111, 114, -431),
    (224, 225, -331),
    (514, 515, -421),
    (514, 422, -435),
    (123, -131, -134),
    (223, -231, -234),
    (513, -521, -524),
    (211, -131, -132),
    (213, -224, -332),
    (221, -332, -333),
    (511, -422, -423),
    (122, -132, -133, -135),
    (212, -225, -231, -232),
    (222, -232, -233, -235),
    (313, -321, -324, -333),
    (323, 324, 325, -334),
    (413, 414, 415, -424),
    (411, 414, 423, -434),
    (512, -522, -523, -525),
    (515, 521, 522, -535),
    (112, 113, 115, -531),
    (124, 125, -431, -531),
    (311, -122, 132, -134),
    (121, -432, -532, -433, -533),
    (312, -222, -322, 324, 232, -234, -334),
    (412, 512, -414, -522, 424, 524, -534),
)
L = "0"
X = tuple(str(i) + "000" for i in range(1, 6))
G = ((), (3, 0, 0), (1, 0, 0), (1, 2, 0), (5, 0, 0), (3, 2, 0))
GROUPS = ((), (2,), (2, 3), (1, 2, 3), (), (1, 2, 3, 4, 5))
COLOR = (0, 2, 1, 3, 4, 5)
CODE = 43


class Rejected(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Rejected(label)


def leaves(t):
    return [i for i, c in enumerate(t) if c == L]


def graft(t, j, u):
    i = leaves(t)[j]
    return t[:i] + u + t[i + 1:]


def glue(i, a, b, c):
    return str(i) + a + b + c


@lru_cache(None)
def kids(t):
    ends = [1]
    bal = 0
    for j in range(1, len(t)):
        if bal == 0:
            bal = 1
        bal += -1 if t[j] == L else 2
        if bal == 0:
            ends.append(j + 1)
    need(len(ends) == 4, "ternary parse")
    return tuple(t[a:b] for a, b in zip(ends, ends[1:]))


@lru_cache(None)
def alltrees(k):
    if k == 0:
        return (L,)
    return tuple(glue(i, a, b, c) for h in range(k) for j in range(k - h) for i in range(1, 6)
                 for a, b, c in product(alltrees(h), alltrees(j), alltrees(k - h - j - 1)))


def plus(d, t, v):
    if v:
        b = d.get(t, 0) + v
        if b:
            d[t] = b
        else:
            d.pop(t, None)


@lru_cache(None)
def star(a, b):
    if a == ():
        return {b: 1}
    if b == ():
        return {a: 1}
    d = {}
    for t, v in star(a[1], b).items():
        plus(d, (a[0], t), v)
    for t, v in star(a, b[0]).items():
        plus(d, (t, b[1]), v)
    return d


def dend(f, g, left):
    d = {}
    for a, m in f.items():
        for b, n in g.items():
            if left:
                for t, v in star(a[1], b).items():
                    plus(d, (a[0], t), m * n * v)
            else:
                for t, v in star(a, b[0]).items():
                    plus(d, (t, b[1]), m * n * v)
    return d


@lru_cache(None)
def evaluate(t):
    if t == L:
        return {((), ()): 1}
    a, b, c = map(evaluate, kids(t))
    i = int(t[0])
    if i < 4:
        return dend(a, dend(b, c, i != 3), i != 1)
    return dend(dend(a, b, i == 5), c, False)


def relations():
    rows = []
    for rr in DATA:
        r = {}
        for v in rr:
            i, j, h = map(int, str(abs(v)))
            t = graft(X[i - 1], j - 1, X[h - 1])
            plus(r, t, 1 if v > 0 else -1)
        d = {}
        for t, c in r.items():
            for a, b in evaluate(t).items():
                plus(d, a, b * c)
        need(not d, "published relation fails")
        rows.append(r)
    return rows


def paths(t, w=0, path=()):
    if t == L:
        yield w, (len(path), path)
    else:
        for j, u in enumerate(kids(t)):
            yield from paths(u, w - (j == 2), path + (COLOR[int(t[0])],))


@lru_cache(None)
def order(t):
    p = tuple(paths(t))
    return len(p), tuple(x for x, _ in p), tuple(y for _, y in p)


def pivot(p, row):
    while row:
        m = min(row)
        v = row[m]
        if m not in p:
            need(abs(v) == 1, "nonunit integer pivot")
            p[m] = {j: c * v for j, c in row.items()}
            return
        for j, c in p[m].items():
            plus(row, j, -v * c)


def ruleset(rows):
    ts = sorted(alltrees(2), key=order, reverse=True)
    idx = {t: j for j, t in enumerate(ts)}
    p = {}
    for r in rows:
        pivot(p, {idx[t]: v for t, v in r.items()})
    for m in sorted(p, reverse=True):
        for h, v in tuple(p[m].items()):
            if h != m and h in p:
                for j, c in p[h].items():
                    plus(p[m], j, -v * c)
    rules = {ts[m]: {ts[h]: -c for h, c in row.items() if h != m} for m, row in p.items()}
    need(len(rules) == 33, "quadratic rank")
    for i, x in enumerate(X, 1):
        for j, group in enumerate(G[i]):
            got = tuple(h for h, y in enumerate(X, 1) if graft(x, j, y) not in rules)
            want = GROUPS[group] if j != 2 else GROUPS[5]
            need(got == want, "forbidden edges")
    return rules


def compose(p, k):
    if k == 2:
        yield from p
        return
    seen = set()
    for r in compose(p, k - 1):
        for x in X:
            for j in range(2 * k + 2):
                if j < 2 * k - 1:
                    row = {graft(t, j, x): v for t, v in r.items()}
                else:
                    row = {graft(x, j - (2 * k - 1), t): v for t, v in r.items()}
                key = tuple(sorted(row.items()))
                if key not in seen:
                    seen.add(key)
                    yield row


def ranks(rows):
    out = []
    for k in (2, 3, 4):
        cols = {t: i for i, t in enumerate(sorted(alltrees(k)))}
        p = {}
        n = 0
        for row in compose(rows, k):
            pivot(p, {cols[t]: v for t, v in row.items()})
            n += 1
        out.append((len(cols), n, len(p)))
    need(out == [(75, 33, 33), (1500, 1320, 1071), (34375, 45375, 29513)], "context ranks")
    return out


def subst(t, a):
    return "".join(next(a) if c == L else c for c in t)


def reductions(t, rules):
    if t == L:
        return
    s = list(kids(t))
    for j, u in enumerate(s):
        if u == L:
            continue
        pattern = graft(X[int(t[0]) - 1], j, X[int(u[0]) - 1])
        if pattern in rules:
            args = s[:j] + list(kids(u)) + s[j + 1:]
            yield {subst(y, iter(args)): v for y, v in rules[pattern].items()}
        for child in reductions(u, rules):
            yield {glue(t[0], *(s[:j] + [y] + s[j + 1:])): v for y, v in child.items()}


def diamond(rules):
    @lru_cache(None)
    def nf(t):
        r = next(reductions(t, rules), None)
        return {t: 1} if r is None else expand(t, r)

    def expand(t, r):
        d = {}
        for y, v in r.items():
            need(order(y) < order(t), "context order")
            for z, c in nf(y).items():
                plus(d, z, v * c)
        return d

    hist = [0, 0, 0]
    for t in alltrees(3):
        rs = list(reductions(t, rules))
        hist[len(rs)] += 1
        if len(rs) == 2:
            need(expand(t, rs[0]) == expand(t, rs[1]), "S-polynomial")
    need(hist == [429, 822, 249], "overlap census")
    return hist


def cat(n):
    return comb(2 * n, n) // (n + 1)


def b2(t):
    w = []
    while t != L:
        need(t[0] == "2", "B word")
        t, m, r = kids(t)
        need(m == L, "B middle")
        w.append((0, r))
    return w


def cw(t):
    w = []
    while t[0] == "3":
        l, t, r = kids(t)
        w.extend(b2(l))
        w.append((1, r))
    return w + b2(t)


@lru_cache(None)
def to_binary(t):
    a = []
    while t[0] == "4":
        t, m, r = kids(t)
        need(m == L, "F spine")
        a.append(r)
    extra = []
    if t[0] == "5":
        t, m, r = kids(t)
        extra = [(1, r)] + cw(m)
    zeros = []
    while t[0] == "1":
        t, m, r = kids(t)
        need(m == L, "S spine")
        zeros.append((0, r))
    def even(w):
        y = ()
        for bit, u in reversed(w):
            v = to_binary(u)
            y = (v, y) if bit == 0 else (y, v)
        return y
    y = (even(cw(t)), even(zeros + extra))
    for u in reversed(a):
        y = (y, to_binary(u))
    return y


@lru_cache(None)
def binary(n):
    if n == 0:
        return ((),)
    return tuple((a, b) for h in range(n) for a, b in product(binary(h), binary(n - 1 - h)))


def check_counts(rules):
    max_sizes = []
    for k in range(5):
        normal = [t for t in alltrees(k) if next(reductions(t, rules), None) is None]
        want = binary(2 * k + 1)
        images = set(map(to_binary, normal))
        need(len(normal) == len(images) == cat(2 * k + 1) and images == set(want), "bijection")
        columns = {y: i for i, y in enumerate(sorted(want))}
        pivots = {}
        width = 0
        for t in normal:
            ev = evaluate(t)
            width = max(width, len(ev))
            pivot(pivots, {columns[y]: v for y, v in ev.items()})
        need(len(pivots) == len(want), "integral image rank")
        max_sizes.append(width)
    need(max_sizes == [1, 1, 6, 31, 216], "evaluation support")
    nmax = 18
    nums = [[0] * (nmax + 1) for _ in X]
    for k in range(1, nmax + 1):
        for i in range(1, 6):
            groups = (G[i][0], G[i][1], 5)
            words = [[1] + [sum(nums[j - 1][h] for j in GROUPS[g]) for h in range(1, k)] for g in groups]
            nums[i - 1][k] = sum(words[0][h] * words[1][a] * words[2][k - 1 - h - a]
                                  for h in range(k) for a in range(k - h))
        need(sum(row[k] for row in nums) == cat(2 * k + 1), "Hilbert series")


def source_check():
    root = Path(__file__).resolve().parent
    arc = root.joinpath("sources", "2512.11703v2.tar.gz")
    if not arc.is_file():
        return
    with tarfile.open(str(arc), "r:gz") as f:
        text = f.extractfile("latex-VSDO-17-short-revised.tex").read().decode()
    i = text.index("% new sorted relation")
    blocks = text[i:text.index(r"\end{theorem}", i)].split("% new sorted relation")[1:]
    pattern = r"^\s*([+-]?)\s*((?:\(\(|\(v,\(|\(v,w,\()[v-z,]+\)_([1-5])[v-z,]*\)_([1-5]))"
    rows = []
    for b in blocks:
        r = []
        for sign, mon, h, i in re.findall(pattern, b, re.M):
            j = mon.index("(", 1) // 2 + 1
            r.append((100 * int(i) + 10 * j + int(h)) * (-1 if sign == "-" else 1))
        rows.append(tuple(r))
    need(tuple(rows) == DATA, "source concordance")


def audit():
    rows = relations()
    source_check()
    rules = ruleset(rows)
    need(diamond(rules) == [429, 822, 249], "diamond")
    out = ranks(rows)
    check_counts(rules)
    print("Integral unit pivots (columns, distinct contexts, rank):", out)
    print("All 33 rows evaluate to zero; 249/249 ambiguities join over Z.")
    print("Normal evaluations have integral unit pivots through n=9; max supports 1,1,6,31,216.")
    print("Bijection exhaustive at n=1,3,5,7,9; grammar counts through n=37.")


def mutate():
    lines = Path(__file__).read_text(encoding="ascii").splitlines(True)
    ix = lines.index("DATA = (\n") + 1
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    need(sys.flags.dont_write_bytecode and sys.flags.no_site, "use -B -S for mutation gate")
    with tempfile.TemporaryDirectory() as tmp:
        jobs = []
        for j, row in enumerate(DATA):
            old = lines[ix + j]
            new = old.replace("(" + str(row[0]) + ",", "(" + str(-row[0]) + ",", 1)
            jobs.append((ix + j, new, "published relation fails"))
        extras = [
            ("return dend(dend(a, b, i == 5)", "i == 5", "i == 4", "published relation fails"),
            ("return dend(a, dend(b, c, i != 3)", "i != 1", "i == 1", "published relation fails"),
            ("plus(d, (a[0], t), m * n * v)", "(a[0], t)", "(t, a[0])", "published relation fails"),
            ("w - (j == 2)", "j == 2", "j == 0", "forbidden edges"),
            ("COLOR = (0, 2, 1, 3, 4, 5)", "2, 1", "1, 2", "forbidden edges"),
            ("got == want", "got == want", "got != want", "forbidden edges"),
            ("expand(t, rs[0]) == expand(t, rs[1])", "==", "!=", "S-polynomial"),
            ("hist == [429, 822, 249]", "822", "823", "overlap census"),
            ("images = set(map(to_binary, normal))", "normal))", "normal[1:]))", "bijection"),
            ("return comb(2 * n, n) // (n + 1)", "n + 1", "n + 2", "bijection"),
        ]
        for tag, old, new, reason in extras:
            matches = [j for j, t in enumerate(lines[:lines.index("def mutate():\n")]) if tag in t]
            need(len(matches) == 1, "mutation site")
            j = matches[0]
            jobs.append((j, lines[j].replace(old, new, 1), reason))
        for k, (j, new, reason) in enumerate(jobs):
            copy = list(lines)
            copy[j] = new
            need(sum(a != b for a, b in zip(lines, copy)) == 1, "physical line mutation")
            f = Path(tmp).joinpath("changed_%02d.py" % k)
            f.write_bytes("".join(copy).encode("ascii"))
            r = subprocess.run([sys.executable] + flags + [str(f)], capture_output=True)
            need(r.returncode == CODE and not r.stderr and r.stdout == ("REJECT " + reason + "\n").encode("ascii"),
                 "unrecognized mutant outcome %d" % k)
    print("43/43 physical mutations rejected at designated checks; exit=43; stderr empty.")


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif not sys.argv[1:]:
            audit()
        else:
            raise Rejected("unknown arguments")
    except Rejected as exc:
        print("REJECT", str(exc))
        sys.exit(CODE)
