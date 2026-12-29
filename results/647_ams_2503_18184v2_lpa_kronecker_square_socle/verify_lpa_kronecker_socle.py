"""Exact finite graph certificates. Run without options, or with --mutate."""
import itertools
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter

sys.stdout.reconfigure(encoding="ascii", newline="\n")
sys.stderr.reconfigure(encoding="ascii", newline="\n")


class Failed(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Failed(label)


def V(g):
    return set(range(len(g)))


def product(g, h):
    n = len(h)
    return tuple(tuple(a * n + b for a in x for b in y) for x in g for y in h)


def restrict(g, removed):
    vs = sorted(V(g) - set(removed))
    index = dict((v, i) for i, v in enumerate(vs))
    return tuple(tuple(index[w] for w in g[v] if w in index) for v in vs)


def close(g, subset):
    h = set(subset)
    while True:
        nxt = h | {w for v in h for w in g[v]}
        nxt |= {v for v in V(g) if g[v] and set(g[v]) <= h}
        if nxt == h:
            return h
        h = nxt


def line(g, v):
    seen = set()
    while v not in seen:
        seen.add(v)
        if not g[v]:
            return True
        if len(g[v]) != 1:
            return False
        v = g[v][0]
    return False


def soc(g):
    return close(g, [v for v in V(g) if line(g, v)])


def long_lived(g):
    live = V(g)
    for unused in g:
        live = {v for v in V(g) if any(w in live for w in g[v])}
    return live


def kernel(g, h, a, b):
    n = len(h)
    return {x * n + y for x in V(g) for y in V(h) if x in a or y in b}


def compare(g, h):
    p = product(g, h)
    a, b = soc(g), soc(h)
    z = kernel(g, h, a, b)
    need(a == V(g) - long_lived(g), "cycle basin")
    need(soc(p) == z, "soc kernel")
    c = restrict(p, z)
    need(c == product(restrict(g, a), restrict(h, b)), "quotient product")
    need(not soc(c), "terminal socle")
    need(all(c), "core sinks")
    return p, z


def lattice(g):
    n = len(g)
    flags = [sum(1 << w for w in set(row)) for row in g]
    def ok(k):
        for i, m in enumerate(flags):
            if k & (1 << i):
                if m & ~k:
                    return False
            elif m and not (m & ~k):
                return False
        return True
    all_masks = {k for k in range(1 << n) if ok(k)}
    def mask(s):
        return sum(1 << i for i in s)
    reached = {0}
    for v in range(n):
        reached |= {mask(close(g, {v} | {j for j in range(n) if k & (1 << j)})) for k in reached}
    need(all_masks == reached, "lattice")
    return len(reached)


def profiles(g, bound):
    rows = [[(i, ())] for i in range(len(g))]
    levels = [rows]
    for j in range(bound):
        new = [[] for _ in g]
        for v, paths in enumerate(rows):
            for i, w in enumerate(g[v]):
                for start, path in paths:
                    new[w].append((start, path + ((v, i),)))
        rows = new
        levels.append(rows)
    normal, frontier = Counter(), Counter()
    for i, a in enumerate(levels):
        for j, b in enumerate(levels):
            for w in range(len(g)):
                if max(i, j) == bound or not g[w]:
                    frontier[i - j] += len(a[w]) * len(b[w])
                for _, x in a[w]:
                    for _, y in b[w]:
                        bad = x and y and x[-1] == y[-1] and x[-1][1] == 0
                        if not bad:
                            normal[i - j] += 1
    frontier = +frontier
    need(normal == frontier, "CK normal and terminal refinement")
    return normal


def dims(p):
    return tuple(p[j] for j in sorted(p))


def weak(g):
    unseen = V(g)
    parts = []
    while unseen:
        active = {min(unseen)}
        while True:
            nxt = active | {w for v in active for w in g[v]} | {v for v in V(g) if set(g[v]) & active}
            if nxt == active:
                break
            active = nxt
        unseen -= active
        parts.append(len(active))
    return sorted(parts)


def infinite_templates(m, i, j):
    def edges(x):
        if x == -1:
            return (-1,) * m + (0,)
        return (x + 1,)
    def row(x, y):
        return [(u, v) for u in edges(x) for v in edges(y)]
    core = lambda p: p[0] < 0 or p[1] < 0
    need(row(i, j) == [(i + 1, j + 1)], "ray square")
    for p, q in [((-1, i), (-1, i + 1)), ((j, -1), (j + 1, -1))]:
        need([r for r in row(*p) if core(r)] == [q] * m, "mixed multiplicity")
    nr = Counter((u < 0, v < 0) for u, v in row(-1, -1))
    need((nr[True, True], nr[True, False], nr[False, True], nr[False, False]) == (m*m, m, m, 1), "hub")


CASES = {
    "A2": ((1,), ()),
    "A3": ((1,), (2,), ()),
    "star": ((1, 2, 3), (), (), ()),
    "fork": ((2,), (2,), ()),
    "diamond": ((1, 2), (3,), (3,), ()),
    "R1": ((0,),),
    "R2": ((0, 0),),
    "loop_sink_split": ((0,), ()),
    "Toeplitz": ((0, 1), ()),
    "source_loop": ((1,), (1,)),
    "two_cycles_bridge": ((1,), (0, 2), (2,)),
    "C2": ((1,), (0,))
}


def test():
    r1, r2, c2 = (CASES[k] for k in ("R1", "R2", "C2"))
    t = CASES["Toeplitz"]
    need(product(t, t) == ((0, 1, 2, 3), (), (), ()), "Toeplitz square")
    need(weak(product(c2, c2)) == [2, 2], "cycle gcd")
    need(weak(product(c2, ((1,), (2,), (0,)))) == [6], "cycle lcm")
    need(soc(t) == {1} and soc(product(t, t)) == {1, 2, 3}, "Toeplitz kernel")
    need(restrict(t, {1}) == r1 and restrict(r2, set()) == r2, "quotient edges")
    need(close(((), ()), set()) == set(), "no vacuous sinks")
    need(close(((1,), ()), {0}) == {0, 1}, "heredity")
    need(not line(r1, 0) and not line(((1, 1), ()), 0), "cycle or branching")
    need(line(((1,), ()), 0), "terminating line")
    need(profiles(r2, 2)[0] == 16, "rose CK dimensions")
    need(profiles(r2, 2)[1] == 8, "rose grading")
    need(lattice(((), ())) == 4, "independent sinks")
    for m in (2, 3, 5):
        for i in (0, 1, 7, 1000000):
            infinite_templates(m, i, i + 31)
    counts = []
    for name, g in CASES.items():
        p, z = compare(g, g)
        c = restrict(p, z)
        a = restrict(g, soc(g))
        k, l = lattice(g), lattice(p)
        for b in range(4):
            v, w = profiles(a, b), profiles(c, b)
            need(w == +Counter({d: n*n for d, n in v.items()}), "sinkless frontier diagonal")
        gp, pp = profiles(g, 3), profiles(p, 3)
        if not long_lived(g):
            need(dims(gp) == dims(profiles(g, 4)), "full DAG basis")
            need(dims(pp) == dims(profiles(p, 4)), "full square DAG basis")
        counts.append((name, len(z), k, l, dims(gp), dims(pp)))
    total = 0
    for n, q in [(1, 2), (2, 2), (3, 2), (2, 3)]:
        for word in itertools.product(range(q), repeat=n*n):
            g = tuple(tuple(j for j in range(n) for _ in range(word[i*n + j])) for i in range(n))
            compare(g, g)
            compare(g, t)
            total += 1
    return counts, total


EDITS = (
    ("a * n + b for a in x for b in y", "b * n + a for a in x for b in y"),
    ("if w in index", "if w in index and w != v"),
    ("if g[v] and set(g[v]) <= h", "if set(g[v]) <= h"),
    ("h | {w for v in h for w in g[v]}", "set(h)"),
    ("len(g[v]) != 1", "len(set(g[v])) != 1"),
    ("v = g[v][0]\n    return False", "v = g[v][0]\n    return True"),
    ("if x in a or y in b", "if x in a and y in b"),
    ("if any(w in live for w in g[v])", "if all(w in live for w in g[v])"),
    ("if m & ~k:", "if m and not (m & ~k):"),
    ("elif m and not (m & ~k):", "elif not (m & ~k):"),
    ("if max(i, j) == bound", "if min(i, j) == bound"),
    ("x[-1][1] == 0", "x[-1][1] == -1"),
    ("normal[i - j] += 1", "normal[i + j] += 1"),
    ("path + ((v, i),)", "path + ((v, 0),)"),
    ("return (-1,) * m + (0,)", "return (-1,) + (0,)"),
    ("return (x + 1,)", "return (x + 2,)"),
    ("p[0] < 0 or p[1] < 0", "p[0] < 0 and p[1] < 0")
)


def mutate():
    me = pathlib.Path(__file__).read_text(encoding="ascii")
    base, sep, tail = me.partition("\nEDITS = (")
    need(bool(sep), "edit boundary")
    with tempfile.TemporaryDirectory() as tmp:
        target = pathlib.Path(tmp).joinpath("mutant.py")
        for i, (old, new) in enumerate(EDITS, 1):
            need(base.count(old) == 1, "edit uniqueness " + str(i))
            target.write_bytes((base.replace(old, new) + sep + tail).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            r = subprocess.run(cmd + [str(target)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            need(r.returncode == 1 and r.stdout.startswith(b"FAIL ") and not r.stderr, "live mutant " + str(i))
            print("KILL", i, r.stdout.decode("ascii").strip())
    print("mutants_killed", len(EDITS))


def main():
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    else:
        need(not sys.argv[1:], "invalid option")
        items, total = test()
        for item in items:
            print(*item)
        print("exhaustive_graph_cases", total, "product_checks", 2*total)
        print("PASS")


if __name__ == "__main__":
    try:
        main()
    except Failed as why:
        print("FAIL", why)
        raise SystemExit(1)
