"""Offline, deterministic coloured multipartite frame audit. Python 3.9 standard library."""
import itertools
from pathlib import Path
import random
import subprocess
import sys
import tempfile

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def need(ok, what):
    if not ok:
        raise Mismatch(what)


def classify(keys):
    index = {}
    return [index.setdefault(k, len(index)) for k in keys]


def actual(parts):
    world = [(i, c) for i, part in enumerate(parts) for c in part]
    edges = [[j for j, (h, d) in enumerate(world) if h != i] for i, c in world]  # M01
    return world, edges


def one_step(labels, edges):
    return classify((a, frozenset(labels[j] for j in nb)) for a, nb in zip(labels, edges))  # M02


def eqpart(a, b):
    return classify(a) == classify(b)


def peel(parts):
    world, edges = actual(parts)
    palette = set(c for i, c in world)
    live = set(range(len(parts)))  # M03
    label = [c for i, c in world]
    strict = 0
    idle = False
    for t in range(len(parts) + 2):
        predicted = [(c, -1 if i in live else i) for i, c in world]  # M04
        need(eqpart(label, predicted), "residual descriptor")
        supp = {c: {i for i in live if c in parts[i]} for c in palette}  # M05
        private = {next(iter(s)) for s in supp.values() if len(s) == 1}  # M06
        updated = one_step(label, edges)
        change = not eqpart(label, updated)
        need(not (idle and change), "a fixed partition restarted")
        if change:
            need(any(1 < len(s) and s & private for s in supp.values()), "private plus shared")
            strict += 1
        else:
            idle = True
        live.difference_update(private)  # M07
        label = updated
    need(strict <= len(palette) - 1, "single depth bound")
    return strict


def tuned(parts):
    world, edges = actual(parts)
    palettes = [frozenset(p) for p in parts]
    cell = [(c, palettes[i]) for i, c in world]  # M08
    types = set(cell)
    need(len(types) <= len(set(c for i, c in world)) ** 2, "square bound")
    for x, (i, c) in enumerate(world):
        seen = {cell[j] for j in edges[x]}  # M09
        pred = {(b, t) for b, t in types if t != palettes[i] or palettes.count(t) >= 2}  # M10
        need(seen == pred, "bounded morphism")


def fixtures():
    for p in [((0, 1), (1, 2), (2, 2)), ((0, 1), (0, 1)), ((0, 1), (2, 3)), ((1, 1), (0, 0))]:
        tuned(p)
        peel(p)
    need(peel(((0, 1), (1, 2), (2, 2))) == 2, "chain has depth two")
    need(peel(((0, 1), (2, 3))) == 0, "two private colours in each part")
    choices = list(itertools.combinations_with_replacement(range(3), 2))
    total = 0
    for h in range(2, 6):
        for p in itertools.combinations_with_replacement(choices, h):
            peel(p)
            tuned(p)
            total += 1
    rng = random.Random(1930615)
    for _ in range(400):
        q = rng.randrange(1, 8)
        p = [tuple(rng.randrange(q) for _ in range(rng.randrange(1, 7))) for _ in range(rng.randrange(2, 8))]
        peel(p)
    return total


def union(parts, more):
    w, e = actual(parts)
    v, f = actual(more)
    n = len(w)
    edges = e + [[n + j for j in nb] for nb in f]  # M11
    return w, v, edges


def sat_diamond(points, edges):
    return {x for x, row in enumerate(edges) if any(y in points for y in row)}  # M12


def witness(m):
    parts = [(i, i + 1) for i in range(m)] + [(m, m)]  # M13
    more = parts + [(m, m)]  # M14
    w, v, e = union(parts, more)
    n = len(w)
    need(n == 2 * (m + 1) and len(v) == n + 2, "witness sizes")
    label = [c for i, c in w + v]
    truth = {x for x, c in enumerate(label) if c == 0}  # M15
    for t in range(m + 3):
        if t <= m:
            expected = [(c, min(i, m) if 1 <= c <= t else -1) for i, c in w + v]  # M16
            need(eqpart(expected, label), "cross-model chain types")
            need(len(set(label[:n])) == m + 1 + t, "one split per step")
        if t == m + 1:
            agree = [label[i] == label[n + i] for i in range(n)]
            need(agree == [i < 2 * m for i in range(n)], "next step, terminals only")
        if t == m + 2:
            need(all(label[i] != label[n + i] for i in range(2 * m)), "nonterminal split")
        label = one_step(label, e)
    for t in range(1, m + 1):
        reach = sat_diamond(truth, e)
        truth = {x for x, (i, c) in enumerate(w + v) if c == t and x in reach}  # M17
        target = {x for x, (i, c) in enumerate(w + v) if min(i, m) == t and c == t}
        need(truth == target, "direct semantics of D")
    inner = truth & sat_diamond(truth, e)  # M18
    result = sat_diamond(inner, e)  # M19
    need(result == set(range(n, n + len(v))), "separating formula global truth set")


def canonical(q):
    pals = [tuple(sorted(set(pair))) for pair in itertools.combinations_with_replacement(range(q), 2)]  # M20
    shapes, colours = [], []
    for counts in itertools.product(range(3), repeat=len(pals)):  # M21
        if sum(counts) < 2:  # M22
            continue
        base = len(colours)
        groups = []
        for p, r in zip(pals, counts):
            if r:
                lo = len(colours)
                colours.extend(p)  # M23
                groups.append((lo, len(colours), r))
        shapes.append((base, len(colours), groups))
    return shapes, colours


def global_counts(q):
    shapes, labels = canonical(q)
    h = q * (q + 1) // 2
    need(len(shapes) == 3 ** h - h - 1, "canonical class size")
    need(len(labels) == 2 * q * q * 3 ** (h - 1) - q * q, "canonical pointed count")
    counts = [q]
    for rnd in range(q + 4):
        table = {}
        newer = []
        for begin, end, groups in shapes:
            full = frozenset(labels[begin:end])  # M24
            if q <= 2:
                parts = [tuple(labels[a:b]) for a, b, r in groups for _ in range(r)]
                small, adj = actual(parts)
                local = []
                for i, r in enumerate(parts):
                    first = next(x for x, (j, c) in enumerate(small) if j == i)
                    local.append(frozenset(small[y][1] for y in adj[first]))
                cursor = 0
            for lo, hi, mult in groups:
                if mult == 1:  # M25
                    visible = frozenset(labels[begin:lo] + labels[hi:end])  # M26
                else:
                    visible = full  # M27
                if q <= 2:
                    need(visible == local[cursor], "per-palette raw successor types")
                    cursor += mult
                for x in range(lo, hi):
                    key = labels[x], visible  # M28
                    newer.append(table.setdefault(key, len(table)))
        n = len(table)
        if n == counts[-1]:  # M29
            break
        need(n > counts[-1], "refinement lost types")
        counts.append(n)
        labels = newer
    else:
        raise Mismatch("class refinement did not stabilize")
    return len(shapes), len(labels), counts


def sample_global():
    n, points, seq = global_counts(2)
    need((n, points, seq[-1], len(seq) - 1) == (23, 68, 22, 3), "binary global types")
    return seq


# Each entry changes one tagged mathematical source line, never a test or an expected constant.
EDITS = (
    ("!=", "=="), ("labels[j]", "a"), ("range(len(parts))", "range(1, len(parts))"),
    ("if i in live", "if i not in live"), ("if c in parts[i]", "if c not in parts[i]"),
    ("len(s) == 1", "len(s) == 2"), ("difference_update", "intersection_update"),
    ("(c, palettes[i])", "(c, frozenset())"), ("edges[x]", "range(len(world))"), (">= 2", ">= 1"),
    ("n + j", "j"), ("any(", "all("), ("(i, i + 1)", "(i, i)"), ("[(m, m)]", "[(0, m)]"),
    ("c == 0", "c == 1"), ("1 <= c <= t", "1 <= c < t"), ("x in reach", "x not in reach"),
    ("truth &", "truth |"), ("sat_diamond(inner, e)", "inner"),
    ("range(q)", "range(1, q)"), ("range(3)", "range(2)"), ("< 2", "< 1"),
    ("extend(p)", "extend(p[:1])"), ("labels[begin:end]", "labels[begin:begin + 1]"),
    ("mult == 1", "mult != 1"), ("labels[hi:end]", "labels[lo:end]"),
    ("= full", "= frozenset()"), ("labels[x], visible", "0, visible"), ("== counts[-1]", ">= counts[-1]"),
)


def exercise(i):
    if i <= 10:
        fixtures()
    elif i <= 19:
        for m in (1, 2, 3):
            witness(m)
    else:
        sample_global()


def run_mutants():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    mode = [sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize]
    flags = ["-B"] * mode[0] + ["-S"] * mode[1] + ["-O"] * mode[2]
    passport = ",".join(map(str, mode))
    with tempfile.TemporaryDirectory() as place:
        for i, (old, new) in enumerate(EDITS, 1):
            tag = "# M%02d\n" % i
            where = [j for j, line in enumerate(lines) if line.endswith(tag)]
            need(len(where) == 1, "mutation location")
            j = where[0]
            need(lines[j].count(old) == 1, "mutation source")
            mutated = lines[:]
            mutated[j] = lines[j].replace(old, new)
            dest = Path(place, "m%02d.py" % i)
            dest.write_bytes("".join(mutated).encode("ascii"))
            cmd = [sys.executable] + flags + [str(dest), "--child", str(i), passport]
            p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=90)
            need((p.returncode, p.stdout, p.stderr) == (23, b"semantic mismatch\n", b""), "survivor %02d" % i)


def main():
    if sys.argv[1:2] == ["--child"]:
        actual_mode = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if ",".join(map(str, actual_mode)) != sys.argv[3]:
            return 91
        try:
            exercise(int(sys.argv[2]))
        except Mismatch:
            print("semantic mismatch")
            return 23
        return 0
    need(sys.argv[1:] in ([], ["--mutate"]), "usage")
    n = fixtures()
    for m in (1, 2, 3, 4, 5, 7, 9, 15):
        witness(m)
    sample_global()
    output = []
    for q in (1, 2, 3, 4):
        models, cells, seq = global_counts(q)
        need(len(seq) - 1 == (0 if q == 1 else q + 1), "global depth")
        if q in (1, 2, 4):
            need(seq[-1] == {1: 1, 2: 22, 4: 4120}[q], "full bisimulation type count")
        output.append("q=%d models=%d cells=%d layers=%s" % (q, models, cells, ",".join(map(str, seq))))
    if "--mutate" in sys.argv:
        run_mutants()
    print("\n".join(output))
    print("systematic=%d random=400 chains=8 mutation_catalogue=%d" % (n, len(EDITS)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
