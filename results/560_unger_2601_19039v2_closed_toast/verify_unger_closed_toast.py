import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Refusal(Exception):
    pass


def ck(test, key):
    if not test:
        raise Refusal(key)


def distance(n, a, b):
    delta = (a - b) % n  # M01
    return min(delta, n - delta)  # M02


def ball(n, group, r):
    return frozenset((a + t) % n for a in group for t in range(-r, r + 1))  # M03


def rim(n, group):
    return frozenset(x for x in group if (x + 1) % n not in group or (x - 1) % n not in group)  # M04


def pieces(n, group, q):
    todo = set(group)
    parts = []
    while todo:
        seed = min(todo)
        seen = {seed}
        while True:
            nxt = set(ball(n, seen, q)) & todo  # M05
            if nxt == seen:
                break
            seen = nxt
        todo.difference_update(seen)
        parts.append(frozenset(seen))
    return tuple(parts)


def partition(cov):
    seen = set()
    cells = []
    for group in cov:
        cells.append(frozenset(group - seen))  # M06
        seen.update(group)  # M07
    return tuple(cells)


def sep(n, a, b, q):
    return ball(n, a, q - 1).isdisjoint(rim(n, b))  # M08


def direct_parts(n, group, q):
    rel = {x: {z for z in group if distance(n, x, z) <= q} for x in group}
    for y in sorted(group):
        for x in sorted(group):
            if y in rel[x]:
                rel[x].update(rel[y])
    return set(frozenset(near) for near in rel.values())


def powers(n):
    return [frozenset(k for k in range(n) if (mask >> k) & 1) for mask in range(1 << n)]


def structural():
    tests = 0
    for n in range(4, 8):
        world = set(range(n))
        for group in powers(n):
            right = {x for x in group if not {(x - 1) % n, (x + 1) % n} <= group}
            ck(rim(n, group) == right, "inner")
            for q in (1, 2, 3):
                want = {x for x in world if any(distance(n, x, y) <= q for y in group)}
                ck(ball(n, group, q) == want, "closed-ball")
                got = pieces(n, group, q)
                ck(set(got) == direct_parts(n, group, q), "components")
                for part in got:
                    h = max(distance(n, u, v) for u in part for v in part)
                    for x in part:
                        ck(grow(n, x, h, group, q) == part, "finite-read")
                        ck(rotation(n, x, shape_of(n, x, part)) == part, "root-transport")
                    ck(rim(n, part) == right & part, "boundary-thinning")
                tests += 1
    for n in (4, 5):
        for q in (1, 2, 3):
            for a, b in itertools.product(powers(n), repeat=2):
                want = all(distance(n, x, y) >= q for x in a for y in rim(n, b))
                ck(sep(n, a, b, q) == want, "order")
                if q >= 2 and want:
                    for c, d in itertools.product(pieces(n, a, q), pieces(n, b, q)):
                        ck(ball(n, c, q - 1).isdisjoint(d) or ball(n, c, q) <= d, "collar")
                    for u, v in itertools.product(pieces(n, a, 1), pieces(n, b, 1)):
                        ck(ball(n, u, 1).isdisjoint(v) or ball(n, u, 1) <= v, "ordinary-collar")
                tests += 1
    return tests


def grow(n, x, h, marked, q):
    window = ball(n, {x}, h)  # M09
    marked = marked & window  # M10
    if x not in marked:
        return frozenset()  # M11
    return next(p for p in pieces(n, marked, q) if x in p)  # M12


def rotation(n, root, shape):
    return frozenset((root + f) % n for f in shape)  # M13


def shape_of(n, root, part):
    return tuple(sorted((y - root) % n for y in part))  # M14


def anchor(part, order):
    return min(part, key=order.__getitem__)  # M15


def decorate(n, x, shape, labels, q):
    offsets = tuple(sorted(ball(n, shape, q)))  # M16
    return tuple(tuple(row.get((x + g) % n, -1) for g in offsets) for row in labels)  # M17


def dependencies(pattern):
    return frozenset(v for row in pattern for v in row if v != -1)  # M18


def schedule(deps, priority):
    done = []
    while len(done) < len(deps):
        ready = [v for v in priority if v not in done and deps[v] <= set(done)]  # M19
        ck(ready, "cycle")
        done.append(ready[0])  # M20
    return tuple(done)


def refine(n, layers, q):
    labels = []
    ledger = []
    dep = []
    for i, group in enumerate(layers):
        row = {}
        order = {x: (x + i + 2) % n for x in range(n)}
        bags = {}
        for p in pieces(n, group, q):
            x = anchor(p, order)
            f = shape_of(n, x, p)
            pat = decorate(n, x, f, labels, q)
            code = (f, pat, (x >> 1) % 2)  # M21
            bags.setdefault(code, set()).add(x)
        for (shape, pattern, bit), roots in sorted(bags.items()):
            block = frozenset(y for x in roots for y in rotation(n, x, shape))  # M22
            ck(not (set(row) & block), "split-twice")
            for y in block:
                row[y] = len(ledger)  # M23
            dep.append(dependencies(pattern))
            ledger.append((i, block, roots, shape, bit))
        ck(set(row) == group, "lost-piece")
        labels.append(row)
    order = schedule(dep, tuple(reversed(range(len(dep)))))
    return ledger, dep, order


def check_refine(n, layers, q):
    ledger, dep, order = refine(n, layers, q)
    for a, (i, block, roots, shape, bit) in enumerate(ledger):
        want = {b for b, row in enumerate(ledger) if row[0] < i and ball(n, block, q) & row[1]}
        ck(want == set(dep[a]), "dependencies")
        ck(set(pieces(n, block, q)) <= set(pieces(n, layers[i], q)), "pieces-unchanged")
        ck(rim(n, block) == block & rim(n, layers[i]), "boundary-identity")
        ck(all((x >> 1) % 2 == bit for x in roots), "closed-root-block")
        ck(all(rotation(n, x, shape) in pieces(n, layers[i], q) for x in roots), "whole")
        ck(all(order.index(b) < order.index(a) for b in want), "retiming")
    for a, b in itertools.combinations(order, 2):
        ck(sep(n, ledger[a][1], ledger[b][1], q), "refined-order")
    ck(set().union(*(v[1] for v in ledger)) == set(range(n)), "refined-cover")
    rev = sum(ledger[a][0] > ledger[b][0] for a, b in itertools.combinations(order, 2))
    return len(ledger), rev


def finite_models():
    cases = blocks = reversals = 0
    for n in (4, 5):
        world = frozenset(range(n))
        for a, b in itertools.product(powers(n), repeat=2):
            for q in (1, 2, 3):
                if not sep(n, a, b, q):
                    continue
                k, r = check_refine(n, (a, b, world), q)
                cases += 1
                blocks += k
                reversals += r
    n = 48
    for q in (1, 2, 3):
        layers = (frozenset({7, 31}), frozenset({17, 41}), ball(n, {7, 31}, q + 1), frozenset(range(n)))
        k, r = check_refine(n, layers, q)
        cases += 1
        blocks += k
        reversals += r
    ck(reversals > 0, "nontrivial-reversal")
    return cases, blocks, reversals


def word_at(w, x, r):
    return tuple(w[(x + g) % len(w)] for g in range(-r, r + 1))  # M24


def period(w):
    n = len(w)
    return min(t for t in range(1, n + 1) if all(w[x] == w[(x + t) % n] for x in range(n)))  # M25


def cylinders(w):
    n = len(w)
    cover = []
    for r in range(1, n + 1):
        groups = {}
        for x in range(n):
            word = word_at(w, x, r)
            if len(set(word)) > 1:  # M26
                groups.setdefault(word, set()).add(x)
        cover.extend(groups.values())
        if cover and set().union(*cover) == set(range(n)):
            break
    return cover


def syndetic(n, group):
    return max(min((y - x) % n for y in group) for x in range(n))  # M27


def gap_steps(n, group):
    return max(min(t for t in range(1, n + 1) if (x + t) % n in group) for x in group)  # M28


def lattice(m, d, a, b):
    return sum(distance(m, x, y) for x, y in zip(a[:d], b[:d]))  # M29


def lattice_color(m, vertex):
    return sum(vertex) % 2  # M30


def split_closed(stages, outside_covers):
    groups = []
    for group, cover in zip(stages, outside_covers):
        cells = partition(cover)
        groups.extend(group & k for k in cells)  # M31
    return tuple(p for p in groups if p)


def feed(ordering, dep):
    used = set()
    order = []
    for a in ordering:
        batch = {a}
        while True:
            new = batch.union(*(dep[x] for x in batch))  # M32
            if new == batch:
                break
            batch = new
        for v in sorted(batch - used):  # M33
            order.append(v)
            used.add(v)
    return tuple(order)


def split_checks():
    world = set(range(5))
    ss = powers(5)
    cases = 0
    for a in ss:
        for b in ss:
            if not a <= b:
                continue
            covers = []
            for earlier in (set(), a):
                rest = world - earlier
                covers.append([rest & {(i + j) % 5 for j in range(3)} for i in range(5)])
            blocks = split_closed((a, b), covers)
            ck(set().union(*blocks) == b, "closed-split-cover")
            ck(sum(map(len, blocks)) == len(b), "closed-split-disjoint")
            cases += 1
    down = [set(), {0}, set(), {1, 2}, {3}]
    ck(feed((4, 1, 0, 2, 3), down) == (0, 1, 2, 3, 4), "prerequisite-closure")
    return cases


def symbolic():
    total = 0
    for n in range(2, 9):
        for w in itertools.product((0, 1), repeat=n):
            if period(w) != n:
                continue
            cov = cylinders(w)
            sets = partition(cov)
            ck(set().union(*sets) == set(range(n)), "cylinder-cover")
            ck(sum(map(len, sets)) == n, "cylinder-partition")
            ck(all(all((x + 1) % n not in a for x in a) for a in cov), "cylinder-independence")
            ck(all(sep(n, a, b, 1) for a, b in itertools.combinations(sets, 2)), "cylinder-toast")
            total += 1
    edges = 0
    for d, m in ((1, 16), (2, 6), (3, 4)):
        vs = list(itertools.product(range(m), repeat=d))
        for a, b in itertools.combinations(vs, 2):
            if lattice(m, d, a, b) == 1:
                ck(lattice_color(m, a) != lattice_color(m, b), "torus-edge")
                edges += 1
    ck(edges == 16 + 72 + 192, "edge-count")
    return total, edges


def small():
    ck(distance(7, 0, 6) == 1 and distance(7, 6, 0) == 1, "wrap")
    ck(ball(8, {0}, 1) == {7, 0, 1}, "halo")
    ck(rim(8, {0, 1, 2}) == {0, 2}, "two-sided")
    ck(pieces(10, {0, 2, 4, 7}, 2) == (frozenset({0, 2, 4}), frozenset({7})), "jump")
    ck(partition([{0, 1}, {1, 2}, {2, 3}]) == ({0, 1}, {2}, {3}), "least-hit")
    ck(sep(8, {0}, {1}, 1) and not sep(8, {0}, {1}, 2), "endpoint")
    ck(grow(10, 0, 2, {0, 1, 2, 3}, 1) == {0, 1, 2}, "finite-window")
    ck(grow(10, 5, 1, {0}, 1) == set(), "absent-root")
    ck(grow(10, 4, 4, {0, 3, 4}, 1) == {3, 4}, "actual-piece")
    ck(rotation(8, 6, (0, 3)) == {6, 1}, "saturate")
    ck(shape_of(8, 6, {6, 1}) == (0, 3), "signed-shape")
    ck(anchor({0, 1, 3}, {0: 4, 1: 2, 3: 3}) == 1, "root-choice")
    ck(decorate(8, 2, (0,), [{1: 8, 2: 5}], 1) == ((5, -1, 8),), "offset-record")
    ck(dependencies(((5, -1), (8, 8))) == {5, 8}, "named-predecessors")
    ck(schedule([set(), set(), {0}], (2, 1, 0)) == (1, 0, 2), "linear-extension")
    k, r = check_refine(16, ({1, 7, 13}, {2, 8, 14}, set(range(16))), 1)
    ck(k > 2 and r > 0, "retimed")
    ck(word_at((0, 1, 1, 0), 0, 1) == (0, 0, 1), "centered-cylinder")
    ck(period((0, 1, 0, 1)) == 2 and period((0, 1, 0)) == 3, "primitive")
    ck(not cylinders((0, 0, 0)), "nonconstant")
    ck(syndetic(8, {1, 5}) == 3 and gap_steps(8, {1, 5}) == 4, "return-gap")
    ck(lattice(6, 2, (0, 3), (5, 5)) == 3 and lattice_color(6, (2, 3)) == 1, "lattice")


EDITS = [
    "(a + b) % n", "max(delta, n - delta)",
    "frozenset((a + t) % n for a in group for t in range(-r, r))",
    "frozenset(x for x in group if (x + 1) % n not in group)",
    "set(ball(n, seen, 1)) & todo",
    "cells.append(frozenset(group))", "seen.clear()",
    "ball(n, a, q).isdisjoint(rim(n, b))", "ball(n, {x}, h + 1)", "marked",
    "frozenset({x})", "pieces(n, marked, q)[0]",
    "frozenset((root - f) % n for f in shape)", "tuple(sorted((root - y) % n for y in part))",
    "max(part, key=order.__getitem__)", "tuple(sorted(ball(n, shape, q - 1)))",
    "tuple(tuple(row.get((x - g) % n, -1) for g in offsets) for row in labels)",
    "frozenset(v for row in pattern for v in row)",
    "[v for v in priority if v not in done]", "done.append(ready[-1])",
    "(f, pat, x % 2)", "frozenset(roots)", "0",
    "tuple(w[(x + g) % len(w)] for g in range(0, r + 1))",
    "len(w)", "if len(set(word)) >= 1:", "0",
    "max(min(t for t in range(1, n + 1) if (x + t) % n in group) for x in group) - 1",
    "max(distance(m, x, y) for x, y in zip(a[:d], b[:d]))", "sum(vertex) % 3",
    "groups.extend(k for k in cells)", "batch | dep[a]", "for v in sorted(batch):",
]


def validate():
    small()
    t = split_checks()
    s = structural()
    f = finite_models()
    w = symbolic()
    return s, f, w, t


def mutations(source):
    lines = source.splitlines()
    opts = []
    if sys.flags.dont_write_bytecode:
        opts.append("-B")
    if sys.flags.no_site:
        opts.append("-S")
    opts.extend(["-O"] * sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        for i, expr in enumerate(EDITS, 1):
            tag = "# M%02d" % i
            ids = [j for j, v in enumerate(lines) if v.endswith(tag)]
            ck(len(ids) == 1, "mutation-locus")
            j = ids[0]
            old = lines[j].split("  #")[0]
            left = old[:len(old) - len(old.lstrip())]
            stmt = old.strip()
            if stmt.startswith("return "):
                replacement = left + "return " + expr
            elif " = " in stmt and not stmt.startswith("if "):
                replacement = left + stmt.split(" = ")[0] + " = " + expr
            else:
                replacement = left + expr
            ck(old != replacement, "mutation-distinct")
            code = list(lines)
            code[j] = replacement
            path = pathlib.Path(tmp, "mutation_%02d.py" % i)
            path.write_bytes(("\n".join(code) + "\n").encode("ascii"))
            res = subprocess.run([sys.executable] + opts + [str(path), "--child"], capture_output=True, timeout=20)
            if res.returncode != 73 or res.stderr or not res.stdout.startswith(b"REJECT "):
                raise Refusal("survived-%02d-%d" % (i, res.returncode))
    return len(EDITS)


def main():
    if sys.argv[1:] == ["--child"]:
        validate()
        return
    data = pathlib.Path(__file__).read_bytes()
    source = data.decode("ascii")
    ck(b"\r" not in data and data.endswith(b"\n") and not source.startswith("#!"), "transport")
    ck(max(map(len, source.splitlines())) <= 115, "width")
    for obj in ast.walk(ast.parse(source)):
        ck(not isinstance(obj, (ast.Assert, ast.Div)), "exact-syntax")
        ck(not (isinstance(obj, ast.Constant) and isinstance(obj.value, float)), "exact-values")
    s, (f, b, r), (w, e), t = validate()
    m = mutations(source)
    print("cycle local and ordered-pair checks:", s)
    print("hierarchies, closed-type analogues, harmless reversals:", f, b, r)
    print("primitive binary words, torus edges:", w, e)
    print("increasing closed-cover finite diagrams:", t)
    print("physical single-line mathematical mutants rejected:", m)


if __name__ == "__main__":
    try:
        main()
    except Refusal as exc:
        print("REJECT", str(exc))
        sys.exit(73)
