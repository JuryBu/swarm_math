"""Finite algebra and graph checks; the cardinal argument is in the paper."""
import ast
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

prod = itertools.product


class Failure(Exception):
    pass


def need(value, label):
    if not value:
        raise Failure(label)


def subsets(n):
    for mask in range(1 << n):
        yield tuple(i for i in range(n) if (mask >> i) & 1)


def comp(f, g):
    return tuple(f[x] for x in g)


def acts(n):
    idem = [f for f in prod(range(n), repeat=n) if comp(f, f) == f]
    return [(p, q) for p in idem for q in idem if comp(p, q) == comp(q, p)]


def maps(src, target, fixed=()):
    for values in prod(target, repeat=len(src)):
        h = dict(zip(src, values))
        if all(h[x] == y for x, y in fixed):
            yield h


def hom(src, pq, rs, h):
    p, q = pq
    r, s = rs
    return all(h[p[x]] == r[h[x]] and h[q[x]] == s[h[x]] for x in src)


def criterion(p, q, a):
    if not a:
        return not p
    old = {(p[x], q[x]) for x in a}
    return all((u, v) in old for u, v in zip(p, q) if u in a and v in a)


def retract(p, q, a):
    if not a:
        return {}
    z = comp(p, q)
    default = z[a[0]]
    h = {}
    for x in range(len(p)):
        u, v, b = p[x], q[x], z[x]
        if x in a:
            h[x] = x
        elif b not in a:
            h[x] = default
        elif u in a and v in a:
            h[x] = next(t for t in a if (p[t], q[t]) == (u, v))
        elif u in a:
            h[x] = u
        elif v in a:
            h[x] = v
        else:
            h[x] = b
    return h


def algebra():
    nacts = nsubs = nsplits = extensions = 0
    for n in range(5):
        dom = tuple(range(n))
        for p, q in acts(n):
            nacts += 1
            for a in subsets(n):
                if any(p[x] not in a or q[x] not in a for x in a):
                    continue
                nsubs += 1
                truth = criterion(p, q, a)
                pins = [(i, i) for i in a]
                brute = any(hom(dom, (p, q), (p, q), h) for h in maps(dom, a, pins))
                need(truth == brute, "monoid finite pp diagram vs two-end test")
                if not truth:
                    continue
                nsplits += 1
                h = retract(p, q, a)
                need(all(h[i] == i for i in a), "retraction fixes old act")
                need(all(h[i] in a for i in dom) and hom(dom, (p, q), (p, q), h), "equivariance")
                if n > 3:
                    continue
                for m in range(3):
                    for rs in acts(m):
                        for k in maps(a, range(m)):
                            if not hom(a, (p, q), rs, k):
                                continue
                            extensions += 1
                            t = {i: k[h[i]] for i in dom}
                            need(hom(dom, (p, q), rs, t) and all(t[i] == k[i] for i in a), "extension")
    return nacts, nsubs, nsplits, extensions


def factors(mul, a, b):
    return any(row[a] == b for row in mul)


def monoids():
    b = [[a & t for t in range(4)] for a in range(4)]
    nil = [[t if a == 3 else a if t == 3 else 0 for t in range(4)] for a in range(4)]
    for tab in (b, nil):
        for a, v, w in prod(range(4), repeat=3):
            need(tab[tab[a][v]][w] == tab[a][tab[v][w]], "associative")
        need(not factors(tab, 1, 2) and not factors(tab, 2, 1), "principal ideals")
    p, q = tuple(b[1]), tuple(b[2])
    need(not criterion(p, q, (0, 1, 2)), "regular act lacks old-old edge")
    return 2


def graph_maps(shape, ed, left, right, fixed, target, same):
    # Return maps on vertex sorts extending the pins and preserving every edge.
    # Edges can be lifted independently from each nonempty target fibre.
    n, m = shape
    lpin, rpin = fixed
    for u in maps(range(n), left, lpin):
        vs = (u,) if same else maps(range(m), right, rpin)
        for v in vs:
            if all(v[i] == j for i, j in rpin) and all((u[x], v[y]) in target for x, y in ed):
                yield u, v


def graph_cases(same):
    # All labelled diagrams with at most two elements in every sort, including parallels.
    shapes = subs = pure = lifts = 0
    for n, m, k in prod(range(3), repeat=3):
        if same and n != m:
            continue
        shape = n, m
        xy = tuple(prod(range(n), range(m)))
        for ed in prod(xy, repeat=k):
            shapes += 1
            for left, right, ei in prod(subsets(n), subsets(m), subsets(k)):
                if same and left != right:
                    continue
                if any(ed[t][0] not in left or ed[t][1] not in right for t in ei):
                    continue
                subs += 1
                sub = tuple(ed[t] for t in ei)
                pins = ([(i, i) for i in left], [(i, i) for i in right])
                witness = next(graph_maps(shape, ed, left, right, pins, sub, same), None)
                # Independent brute evaluation of entire finite anchored positive diagram.
                possible = False
                for ef in maps(range(k), ei, [(i, i) for i in ei]):
                    lcon = pins[0] + [(ed[i][0], ed[ef[i]][0]) for i in range(k)]
                    rcon = pins[1] + [(ed[i][1], ed[ef[i]][1]) for i in range(k)]
                    left_ok = any(1 for _ in maps(range(n), left, lcon + (rcon if same else [])))
                    right_ok = same or any(1 for _ in maps(range(m), right, rcon))
                    if left_ok and right_ok:
                        possible = True
                        break
                need(possible == (witness is not None), "graph pinned pp equality")
                if witness is None:
                    continue
                pure += 1
                # All maps of the subgraph into the two-vertex directed cycle or its two-sorted version.
                target = ((0, 1), (1, 0))
                u, v = witness
                for s in maps(left, (0, 1)):
                    for t in ((s,) if same else maps(right, (0, 1))):
                        if not all((s[x], t[y]) in target for x, y in sub):
                            continue
                        lifts += 1
                        need(all((s[u[x]], t[v[y]]) in target for x, y in ed), "graph object extension")
    return shapes, subs, pure, lifts


def gadget(n):
    edges = set()
    colors = "UMVN"
    for j, c in enumerate(colors):
        for i in range(n):
            for d in (-1, -2):
                pair = ((c, i), (c, d))
                edges.add(pair if j % 2 == 0 else pair[::-1])
    for i in range(n):
        edges.add((("U", i), ("M", i)))
        edges.add((("V", i), ("M", i)))
        edges.add((("V", i), ("N", i)))
        for j in range(n):
            if i != j:
                edges.add((("U", j), ("N", i)))
    return edges


def cycles(n):
    ed = gadget(n)
    tags = "UMVN"
    cls = []
    for k, tag in enumerate(tags):
        side = k % 2
        mark = {(tag, -1), (tag, -2)}
        cand = {t[side] for t in ed}
        got = {x for x in cand if mark <= {t[1 - side] for t in ed if t[side] == x}}
        need(got == {(tag, i) for i in range(n)}, "pp color extraction")
        cls.append(got)
    out = set()
    for a, w, v, z in prod(*cls):
        if (a, w) in ed and (v, w) in ed and (v, z) in ed:
            for b in cls[0]:
                if (b, z) in ed:
                    out.add((a[1], b[1]))
    need(out == {(a, b) for a, b in prod(range(n), repeat=2) if a != b}, "off-diagonal relation")
    return len(out)


def stars():
    counts = []
    for k in range(1, 10):
        u = k + 1
        right = tuple(range(1, k + 1))
        old = (0,) + right
        p = (0,) * len(old) + (u,) * (k + 1)
        q = old + (0,) + right
        need(comp(p, p) == p and comp(q, q) == q and comp(p, q) == comp(q, p), "star actions")
        remap = retract(p, q, old)
        need(criterion(p, q, old) and hom(range(len(p)), (p, q), (p, q), remap), "star retraction")
        nb = {v for t, v in zip(p, q) if t == u and v in old}
        need(nb == set(old), "all old neighbours")
        counts.append(len(nb))
    return tuple(counts)


def obstruct():
    stats = []
    for n in range(1, 6):
        src = {(i, j) for i, j in prod(range(n + 1), repeat=2) if i != j}
        t = {(i, j) for i, j in prod(range(n), repeat=2) if i != j}
        cnt = 0
        for h in prod(range(n), repeat=n + 1):
            cnt += 1
            need(not all((h[i], h[j]) in t for i, j in src), "no map to smaller loopless digraph")
        stats.append(cnt)
    return tuple(stats)


def search():
    vals = (algebra(), graph_cases(False), graph_cases(True), monoids(), tuple(cycles(n) for n in range(1, 7)))
    need(vals == BASELINE, "independent enumerative census")
    ss = stars()
    oo = obstruct()
    need(ss == tuple(range(2, 11)), "star sizes")
    need(oo == (1, 8, 81, 1024, 15625), "pigeonhole domain enumeration")
    return vals, ss, oo


BASELINE = ((668, 5476, 4785, 2798), (43, 709, 197, 713), (25, 167, 57, 31), 2, (0, 2, 6, 12, 20, 30))


CHANGES = (
    ("if comp(f, f) == f", "if comp(f, f) != f"),
    ("if comp(p, q) == comp(q, p)", "if comp(p, q) != comp(q, p)"),
    ("return not p", "return True"),
    ("if u in a and v in a)", "if u in a or v in a)"),
    ("{(p[x], q[x]) for x in a}", "{(p[x], p[x]) for x in a}"),
    ("h[x] = x", "h[x] = default"),
    ("h[x] = default", "h[x] = x"),
    ("h[x] = u", "h[x] = b"),
    ("h[x] = v", "h[x] = b"),
    ("h[x] = b", "h[x] = x"),
    ("row[a] == b", "row[a] != b"),
    ("a & t for t", "a | 0 for t"),
    ("if same and n != m", "if same and (n != m or n == 2)"),
    ("if same and left != right", "if same and (left != right or len(left) == 2)"),
    ("(u[x], v[y]) in target", "(u[x], v[y]) not in target"),
    ("left_ok and right_ok", "left_ok or right_ok"),
    ("if i != j:", "if i == j:"),
    ('(("V", i), ("M", i))', '(("U", i), ("M", i))'),
    ('(("V", i), ("N", i))', '(("V", i), ("M", i))'),
    ("if (b, z) in ed:", "if (b, z) not in ed:"),
    ("q = old + (0,) + right", "q = old + (0,) + old[0:-1]"),
    ("if t == u and v in old", "if t == u and v not in old"),
    ("if i != j}\n        cnt", "if i == j}\n        cnt"),
    ("not all((h[i], h[j]) in t", "not all((h[i], h[i]) not in t"),
)


def mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    main, bank = src.split("\nCHANGES =", 1)
    flags = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    argv = [sys.executable] + ["-B"] * int(flags[0]) + ["-S"] * int(flags[1])
    if flags[2]:
        argv += ["-" + "O" * flags[2]]
    envarg = ",".join(str(int(x)) for x in flags)
    with tempfile.TemporaryDirectory() as td:
        for n, (a, b) in enumerate(CHANGES):
            need(main.count(a) == 1, "mutation anchor " + a)
            new = main.replace(a, b) + "\nCHANGES =" + bank
            need(sum(x != y for x, y in zip(src.splitlines(), new.splitlines())) == 1, "single line")
            ast.parse(new)
            f = Path(td, "trial_%02d.py" % n)
            f.write_bytes(new.encode("ascii"))
            r = subprocess.run(argv + [str(f), "--child", envarg], capture_output=True)
            need(r.returncode == 42 and r.stdout == b"MATH-KILL\n" and not r.stderr, "survived " + str(n))
    print("physical mathematical mutants:", len(CHANGES), "killed")


def main():
    if sys.argv[1:2] == ["--child"]:
        flags = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if sys.argv[2] != ",".join(str(int(x)) for x in flags):
            return 90
        try:
            search()
        except Failure:
            print("MATH-KILL")
            return 42
        return 0
    print("actions/subacts/splits/map-extensions; span and Kronecker diagrams; tables; pp edge counts:")
    print(search())
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    return 0


if __name__ == "__main__":
    sys.exit(main())
