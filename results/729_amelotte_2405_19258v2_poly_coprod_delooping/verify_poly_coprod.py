"""Finite certificates for relative cells in two polyhedral coproduct constructions."""
import itertools
import math
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, msg):
    if not ok:
        raise ValueError("certificate: " + msg)


def pop(s):
    return bin(s).count("1")


def bits(s):
    return [1 << i for i in range(s.bit_length()) if (1 << i) & s]


def below(a, b):
    return (a & b) == a


def closure(gens):
    return {a for g in gens for a in range(g + 1) if below(a, g)}


def maximum(f):
    return sorted(s for s in f if not any(s != t and below(s, t) for t in f))


def shifted(f):
    return all((s ^ j) | i in f for s in f for j in bits(s) for i in bits(j - 1) if not i & s)


def crit(f, supp):
    p = supp & -supp
    return sorted(s for s in f if below(s, supp) and not s & p and (s | p) not in f)


def incidence(s, j):
    return (-1) ** pop(s & (j - 1))


def rank(a):
    a = [row[:] for row in a]
    pivot = 0
    for col in range(len(a[0]) if a else 0):
        k = next((i for i in range(pivot, len(a)) if a[i][col]), None)
        if k is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        for i in range(pivot + 1, len(a)):
            u, v = a[pivot][col], a[i][col]
            a[i] = [u * x - v * y for x, y in zip(a[i], a[pivot])]
            h = math.gcd(*a[i])
            if h:
                a[i] = [x // h for x in a[i]]
        pivot += 1
    return pivot


def shifted_case(f, n):
    check(shifted(f), "fixture not shifted")
    blocks = []
    totals = [0] * (n + 1)
    for supp in range(1, 1 << n):
        faces = sorted(t for t in f if below(t, supp))
        c = crit(f, supp)
        for s in c:
            check(s != 0 and s in maximum(faces), "nonmaximal critical cube")
            blocks.append((supp, s))
            totals[pop(s)] += 1
        for d in range(n + 1):
            cols = [s for s in faces if pop(s) == d]
            rows = [s for s in faces if pop(s) == d - 1]
            higher = [s for s in faces if pop(s) == d + 1]
            down = [[incidence(t, t ^ r) if below(r, t) else 0 for t in cols] for r in rows]
            up = [[incidence(t, t ^ r) if below(r, t) else 0 for t in higher] for r in cols]
            for row in down:
                for k in range(len(higher)):
                    check(sum(v * up[i][k] for i, v in enumerate(row)) == 0, "boundary squared")
            new = [[int(r == s) for r in cols] for s in c if pop(s) == d]
            check(rank(down + new) == rank(down) + len(new), "dependent cocells")
            check(rank(down) + rank(up) + len(new) == len(cols), "missing cocells")
            for v in new:
                check(all(sum(v[i] * up[i][k] for i in range(len(v))) == 0
                          for k in range(len(higher))), "not a cocycle")
    for (_, s), (_, t) in itertools.combinations(blocks, 2):
        check(s & t or (s | t) not in f, "overlapping disjoint-axis boxes")
    return tuple(totals)


def graph(n, es):
    f = set()
    full = (1 << n) - 1
    for s in range(full + 1):
        if all((i | j) in es for i, j in itertools.combinations(bits(s), 2)):
            f.add(s)
    return f


def peo(f, n):
    rest = (1 << n) - 1
    out = []
    while rest:
        for i in bits(rest):
            nb = sum(j for j in bits(rest ^ i) if (i | j) in f)
            if nb in f:
                out.append(i)
                check({t for t in f if below(t, rest ^ i) and (t | i) in f} == closure([nb]),
                      "link at simplicial vertex")
                small = {t for t in f if below(t, rest ^ i)}
                check(small | closure([nb | i]) == {t for t in f if below(t, rest)}, "star pushout")
                rest ^= i
                break
        else:
            return None
    return out


def parts(vs, es):
    groups = [{v} for v in vs]
    for x, y in es:
        unions = [c for c in groups if x in c or y in c]
        groups = [c for c in groups if c not in unions] + [set.union(*unions)]
    return len(groups)


def clique_tree(f):
    v = maximum(f)
    es = []
    cand = sorted(itertools.combinations(v, 2), key=lambda e: (-pop(e[0] & e[1]), e))
    for e in cand:
        if parts(v, es + [e]) < parts(v, es):
            es.append(e)
    return v, es


def graph_case(f, n):
    v, es = clique_tree(f)
    for face in f:
        h = [v0 for v0 in v if below(face, v0)]
        sub = [(x, y) for x, y in es if below(face, x & y)]
        check(parts(h, sub) == 1, "cofinal subtree")
    cs = []
    for supp in range(1, 1 << n):
        out = [v0 for v0 in v if not v0 & supp]
        ed = [(x, y) for x, y in es if not x & y & supp]
        a = [[int(y == v0) - int(x == v0) for v0 in out] for x, y in ed]
        links = [(x, y) for x, y in itertools.combinations(bits(supp), 2) if (x | y) in f]
        c = parts(bits(supp), links) - 1
        check(rank(a) == len(out), "relative H0")
        check(len(ed) - rank(a) == c, "relative H1")
        cs.append(c)
    return tuple(cs)


def hall_ranks(f, n, cap):
    al = [s for s in range(1, 1 << n) for _ in range(pop(s) - 1)]
    r = [0] * (cap + 1)
    for k in range(1, cap // 2 + 1):
        for w in itertools.product(range(len(al)), repeat=k):
            if not all(w < w[i:] + w[:i] for i in range(1, k)):
                continue
            supp = 0
            wt = 0
            for x in w:
                supp |= al[x]
                wt += pop(al[x])
            if wt > cap:
                continue
            c = parts(bits(supp), [(x, y) for x, y in itertools.combinations(bits(supp), 2) if x | y in f]) - 1
            r[wt] += c
            if wt % 2 and 2 * wt <= cap:
                r[2 * wt] += c
    return tuple(r)



def diagram_test(f, n):
    full = (1 << n) - 1
    masks = {(o, t) for t in f for o in range(t + 1) if below(o, t)}
    for o, t in masks:
        for v in bits(t ^ o):
            check((o, t ^ v) in masks and (o | v, t) in masks, "cubical faces")
            check(below(full ^ (o | v), full ^ o), "opposite variance at upper face")
    blocks = [(i, s) for i in range(1, full + 1) for s in crit(f, i)]
    for o, t in masks:
        active = [(i, s) for i, s in blocks if below(s, t ^ o)]
        for i, s in active:
            check(not i & o and below(i, full ^ o), "box outside allowed wedge")
        for (_, s), (_, z) in itertools.combinations(active, 2):
            check(bool(s & z), "disjoint intervals lack a shared axis")
    for i in range(1, full + 1):
        for o, t in masks:
            check((o & i, t & i) in masks, "coordinate deletion")
            barrier = any(below(j, o) for j in bits(i))
            check(barrier == bool(o & i), "upper subcomplex preimage")


def fixtures():
    path = graph(4, {3, 6, 12})
    cycle = graph(4, {3, 6, 12, 9})
    check(crit(cycle, 5) == [4] and crit(cycle, 10) == [8] and 12 in cycle, "cycle box collision")
    check(peo(path, 4) is not None and peo(cycle, 4) is None, "PEO negative control")
    check(not any(shifted({sum(1 << p[i] for i in range(4) if s & (1 << i)) for s in path})
                  for p in itertools.permutations(range(4))), "path is not shifted")
    check(sum(graph_case(path, 4)) == 5, "path multiplicities")
    p3 = graph(3, {3, 6})
    check(hall_ranks(p3, 3, 6) == (0, 0, 1, 0, 0, 0, 0), "cojoin rational ranks")
    check(hall_ranks(path, 4, 6) == (0, 0, 3, 4, 6, 12, 22), "path rational ranks")
    simplex = closure([15])
    boundary = simplex - {15}
    check(shifted_case(boundary, 4) == (0, 0, 0, 1, 0), "tetrahedron boundary")
    mixed = closure([3, 5, 6, 9, 16])
    check(shifted_case(mixed, 5)[2] > 0 and shifted_case(mixed, 5)[1] > 0, "mixed dimensions")
    diagram_test(mixed, 5)
    diagram_test(boundary, 4)
    check(not shifted(cycle) and not shifted(path), "shift test")
    check(shifted_case(simplex, 4) == (0, 0, 0, 0, 0), "simplex")


def exhaustive():
    g = []
    s = []
    for n in range(1, 6):
        full = (1 << n) - 1
        vs = bits(full)
        ps = [a | b for a, b in itertools.combinations(vs, 2)]
        count = 0
        for flags in range(1 << len(ps)):
            f = graph(n, {p for k, p in enumerate(ps) if flags & (1 << k)})
            if peo(f, n) is not None:
                graph_case(f, n)
                count += 1
        g.append(count)
        extra = sorted((x for x in range(1, full + 1) if pop(x) >= 2), key=lambda x: (pop(x), x))
        choices = [{0, *vs}]
        for x in extra:
            choices += [f | {x} for f in choices if all((x ^ j) in f for j in bits(x))
                        and all(((x ^ j) | i) in f for j in bits(x) for i in bits(j - 1) if not i & x)]
        for f in choices:
            shifted_case(f, n)
        s.append(len(choices))
    return g, s


def defects():
    return [
        ("return bin(s).count(\"1\")", "return bin(s).count(\"0\")"),
        ("return (a & b) == a", "return (a & b) == b"),
        ("if below(a, g)", "if a == g"),
        ("s != t and below(s, t)", "s != t and below(t, s)"),
        ("for i in bits(j - 1) if not i & s", "for i in bits(j - 1) if i & s"),
        ("p = supp & -supp", "p = max(bits(supp))"),
        ("and not s & p and", "and s & p and"),
        ("(s | p) not in f", "(s | p) in f"),
        ("(-1) ** pop(s & (j - 1))", "1"),
        ("return pivot", "return max(0, pivot - 1)"),
        ("if pop(s) == d - 1", "if pop(s) == d + 1"),
        ("if pop(s) == d + 1]", "if pop(s) == d + 2]"),
        ("int(r == s) for r in cols", "int(not r == s) for r in cols"),
        ("if all((i | j) in es", "if all((i | j) not in es"),
        ("if (i | j) in f)", "if (i | j) not in f)"),
        ("if nb in f:", "if pop(nb) == 0:"),
        ("return len(groups)", "return len(groups) + 1"),
        ("-pop(e[0] & e[1])", "+pop(e[0] & e[1])"),
        ("if not v0 & supp", "if v0 & supp"),
        ("if not x & y & supp", "if not (x | y) & supp"),
        ("int(y == v0) - int(x == v0)", "int(y == v0)"),
        ("if (x | y) in f]", "if (x | y) not in f]"),
        ("for _ in range(pop(s) - 1)", "for _ in range(pop(s) - 2)"),
        ("if not all(w < w[i:]", "if not all(w <= w[i:]"),
        ("supp |= al[x]", "supp = al[x]"),
        ("wt += pop(al[x])", "wt += 1"),
        ("r[wt] += c", "r[wt] += 2 * c"),
        ("if wt % 2 and", "if not wt % 2 and"),
    ]


def mutate():
    with open(__file__, "r", encoding="ascii") as fd:
        source = fd.read()
    body, sep, rest = source.partition("def defects():")
    check(bool(sep), "mutation boundary")
    expected = str((sys.flags.optimize, sys.flags.no_site, int(sys.dont_write_bytecode)))
    args = [sys.executable]
    args += ["-B"] if sys.dont_write_bytecode else []
    args += ["-S"] if sys.flags.no_site else []
    args += ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory(prefix="poly-coprod-mutants-") as tmp:
        def run(content, n):
            name = os.path.join(tmp, "mutation_" + str(n) + ".py")
            with open(name, "wb") as fd:
                fd.write(content.encode("ascii"))
            return subprocess.run(args + [name, "--probe", expected], capture_output=True, timeout=60)
        control = run(source, 0)
        check(control.returncode == 0 and control.stdout == b"control ok\n" and not control.stderr, "child flags")
        for i, (old, new) in enumerate(defects(), 1):
            check(body.count(old) == 1 and "\n" not in old + new, "mutation anchor " + str(i))
            r = run(body.replace(old, new) + sep + rest, i)
            check(r.returncode != 0 and b"certificate:" in r.stderr, "survived or crashed " + str(i))
    print("Mathematical single-line mutations rejected:", len(defects()))


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--probe":
        actual = str((sys.flags.optimize, sys.flags.no_site, int(sys.dont_write_bytecode)))
        check(actual == sys.argv[2], "child flags differ")
        fixtures()
        print("control ok")
    elif sys.argv[1:] == ["--mutate"]:
        mutate()
    else:
        check(not sys.argv[1:], "unknown option")
        fixtures()
        g, s = exhaustive()
        check(g == [1, 2, 8, 61, 822], "chordal census")
        check(s == [1, 2, 5, 17, 92], "shifted census")
        print("Chordal labelled graphs, n=1..5:", g)
        print("Shifted complexes, fixed order, n=1..5:", s)
        print("P4 rational homotopy ranks in degrees 2..6: 3 4 6 12 22")


if __name__ == "__main__":
    main()
