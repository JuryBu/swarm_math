"""Clean-room finite regression checks. Default mode also runs disk-backed source mutants."""
import ast
import hashlib
import itertools
import math
import pathlib
import random
import subprocess
import sys
import tempfile


class Bad(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Bad(label)


def subsets(n):
    for k in range(2, n + 1):
        yield from itertools.combinations(range(n), k)


def pairs(n):
    return list(itertools.product(range(n), repeat=2))


def symgraph(n, edges):
    return frozenset((x, y) for i, j in edges for x, y in ((i, j), (j, i)) if x != y)


def flag(u, v, value):
    return (u, u if value else v)  # m01


def bit(code):
    return code[0] == code[1]  # m02


def target(g, a, b):
    return (a[0], a[1]) in g and (a[0], b) in g  # m03


def full(g, t, c):
    return ((t[0], t[1]) in g) == bit(c)  # m04


def face(g, t, b, c):
    return ((t[0], b) in g) == bit(c)  # m05


def first_face(x2, y, empty):
    return empty == ()  # m22


def cell(g, t, b, h, f):
    return first_face(t[1], b, ()) and full(g, t, h) and face(g, t, b, f)  # m06


def branches(g, a, u, v):
    h = flag(u, v, (a[0], a[1]) in g)  # m07
    return ((h, flag(u, v, False)), (h, flag(u, v, True)))  # m08


def graph_test(n, g):
    pts = pairs(n)
    table = {}
    nB = nq = 0
    for B in subsets(n):
        u, v = B[:2]
        for k, a in enumerate(pts):
            nB += 1
            rows = branches(g, a, u, v)
            need(all(c in B for h, f in rows for pair in (h, f) for c in pair), "alien-code")
            for b in B:
                nq += 1
                key = u, v, b
                if key not in table:
                    pos = sum(1 << i for i, (s, t) in enumerate(pts) if t in neigh(g, s) and b in neigh(g, s))
                    masks = {}
                    for h, f in itertools.product(((u, u), (u, v)), repeat=2):
                        masks[h, f] = sum(1 << i for i, p in enumerate(pts) if cell(g, p, b, h, f))
                    table[key] = pos, masks
                pos, masks = table[key]
                truth = bool(pos & (1 << k))
                need(truth == target(g, a, b), "truth-oracle")
                right = pos if truth else ~pos
                chosen = rows[int((a[0], b) in g)]
                cm = masks[chosen]
                need(bool(cm & (1 << k)), "cell-excludes-a")
                need(not (cm & ~right), "cell-mixed")
    nb_ref = n * n * ((1 << n) - n - 1)
    nq_ref = n * n * n * ((1 << (n - 1)) - 1)
    need((nB, nq) == (nb_ref, nq_ref), "coverage")
    return nB, nq


def neigh(g, v):
    return {j for i, j in g if i == v}


def models(fast):
    for n in range(2, 4 if fast else 5):
        edges = list(itertools.combinations(range(n), 2))
        for m in range(1 << len(edges)):
            yield n, symgraph(n, [e for j, e in enumerate(edges) if (1 << j) & m])
    if fast:
        return
    for n in (5, 6, 7, 8):
        for seed in (31, 79, 149):
            rng = random.Random(100 * n + seed)
            es = [e for e in itertools.combinations(range(n), 2) if rng.randrange(2)]
            yield n, symgraph(n, es)
    p = 5
    squares = {i * i % p for i in range(1, p)}
    es = [e for e in itertools.combinations(range(p), 2) if (e[0] - e[1]) % p in squares]
    need(len(es) == 5, "paley-five-cycle")
    yield p, symgraph(p, es)


def rado(i, j):
    a, b = sorted((i, j))
    return a < b and bool((b >> a) & 1)  # m09


def extension(S, w):
    return (1 << (w + 1)) | (1 << w) | sum(1 << i for i in S)  # m10


def traces(n):
    B = list(range(n))
    seen = set()
    for m in range(1 << n):
        S = {i for i in B if m & (1 << i)}
        a = extension(S, n)
        need(a > n and rado(a, n), "fresh-neighbor")
        trace = {i for i in B if rado(a, n) and rado(a, i)}
        need(trace == S and rado(a, a) is False, "wrong-rado-trace")
        seen.add(tuple(sorted(trace)))
    need(len(seen) == 1 << n, "trace-count")
    return len(seen)


def bound(n, t, width):
    return max(2, n * width) ** t  # m11


def least_gap(t, width):
    n = 2
    while (1 << n) <= bound(n, t, width):
        n += 1
    return n


def arith():
    for n, t, d in itertools.product(range(1, 8), range(5), range(1, 4)):
        p = 1
        for unused in range(t):
            p *= max(2, sum(d for i in range(n)))
        need(p == bound(n, t, d), "polynomial-bound")
    jumps = [least_gap(t, 1) for t in range(9)]
    need(jumps == [2, 2, 5, 10, 17, 23, 30, 37, 44], "crossovers")
    return jumps


def atom(which, obj, y):
    if which == 0:
        return obj <= y[0]  # m12
    return obj == y[-1]  # m13


def pack(which, obj, B, signed):
    u, v = B[:2]
    if which == 0:
        samples = [t for t in B if obj <= t]  # m14
    else:
        samples = [t for t in B if obj == t]  # m15
    h = min(samples) if samples else u  # m16
    return (h, flag(u, v, bool(samples)), flag(u, v, signed))  # m17


def unpack(which, y, code):
    h, exist, sign = code
    if which == 0:
        raw = h <= y[0]  # m18
    else:
        raw = h == y[-1]  # m19
    return (bit(exist) and raw) == bit(sign)  # m20


def canon(rows, a, B):
    used = [row for row in rows if row[0] == (a[0] <= a[1])]
    need(bool(used), "missing-used")
    return [row if row[0] == (a[0] <= a[1]) else used[0] for row in rows]  # m21


def linear_color(a, y):
    return ((a[0] <= a[1]) ^ (a[1] <= y[0]) ^ (a[0] == y[-1]))


def order_test(n, widths):
    pts = pairs(n)
    counts = [0, 0, 0, 0]
    for B in subsets(n):
        for d in widths:
            A = list(itertools.product(B, repeat=d))
            for a in pts:
                good = a[0] <= a[1]
                old = list(itertools.product([good], (False, True), (False, True)))
                old.append((not good, True, True))
                rows = canon(old, a, B)
                need(len(rows) == 5 and all(h == good for h, f, s in rows), "full-normalization")
                packed = [(pack(0, a[1], B, f), pack(1, a[0], B, s)) for h, f, s in rows]
                for cf, cs in packed:
                    for c in (cf, cs):
                        # Each scalar code is the first coordinate of a sample from A = B**d.
                        diags = [(z,) * d for z in (c[0], *c[1], *c[2])]
                        need(len(diags) == 5 and all(s in A for s in diags), "tuple-sample-count")
                        z = [s[0] for s in diags]
                        need((z[0], (z[1], z[2]), (z[3], z[4])) == c, "tuple-sample-unpacking")
                    need(all(v in B for c in (cf, cs) for v in (c[0], *c[1], *c[2])), "sample-membership")
                for y in A:
                    ref = (a[1] <= y[0], a[0] == y[-1])
                    j = old.index((good, *ref))
                    dv = [(unpack(0, y, c), unpack(1, y, e)) for c, e in packed]
                    need(dv == [(ref[0] == f, ref[1] == s) for h, f, s in rows], "incorrect-decoder")
                    need(all(dv[j]), "same-index-at-a")
                    contains = decoded = False
                    for p in pts:
                        lit = [(atom(0, p[1], y) == f, atom(1, p[0], y) == s) for h, f, s in rows]
                        hh = all((p[0] <= p[1]) == h for h, f, s in rows)
                        new = hh and all(l == v for l, v in zip(lit, dv))
                        if p == a:
                            contains = new
                        if new:
                            counts[2] += 1
                            decoded |= linear_color(p, y)
                            need(rows[j] == (p[0] <= p[1], p[1] <= y[0], p[0] == y[-1]), "old-inclusion")
                            need(linear_color(p, y) == linear_color(a, y), "order-cell-mixed")
                        loose = hh and all(any(l[i] for l in lit) for i in (0, 1))
                        if loose and linear_color(p, y) != linear_color(a, y):
                            counts[3] += 1
                    need(decoded == linear_color(a, y), "existential-decoder")
                    need(contains, "a-removed")
                    counts[1] += 1
                counts[0] += 1
    need(counts[3] > 0, "wrong-independent-union-undetected")
    return tuple(counts)

def other_edges():
    # Empty y has exactly one query and needs no tuple samples.
    for b in ((0, 1), (3, 9)):
        for phi_a in (False, True):
            c = flag(*b, phi_a)
            for phi_x in (False, True):
                in_cell = (phi_x == bit(c))
                need(in_cell == (phi_x == phi_a), "empty-y")
    # At k=1 each selected parameter-only face is true independently of x'.
    # A dominated query in a tournament means s beats v, or s == v.
    totals = []
    for n in range(2, 5):
        ed = list(itertools.combinations(range(n), 2))
        for z in range(1 << len(ed)):
            arcs = {(i, i) for i in range(n)}
            arcs.update((i, j) if (1 << h) & z else (j, i) for h, (i, j) in enumerate(ed))
            for B in subsets(n):
                for r in range(1, len(B) + 1):
                    for S in itertools.combinations(B, r):
                        common = any(all((u, s) in arcs for s in S) for u in B)
                        dominates = all(any((s, u) in arcs for s in S) for u in B)
                        need(common or dominates, "tournament-alternative")
        totals.append(1 << len(ed))
    # Exact numerator and denominator for the tournament first moment.
    n, r = 64, 2
    need(math.comb(n, r) * ((1 << r) - 1) ** (n - r) < (1 << r) ** (n - r), "first-moment")
    return totals


def checks(fast):
    totals = [0, 0, 0]
    for n, g in models(fast):
        cnt, qs = graph_test(n, g)
        totals[0] += 1
        totals[1] += cnt
        totals[2] += qs
    tr = [traces(n) for n in range(2, 5 if fast else 11)]
    jump = arith()
    order = order_test(3 if fast else 5, (1, 2))
    tournaments = other_edges()
    return totals, tr, jump, order, tournaments


# Each substitution changes one executable source line. Failed imports, syntax errors,
# timeouts, stderr, or a merely different stdout are not counted as rejected mutants.
CHANGES = [
    (1, "u if value else v", "v if value else u"),
    (1, "u if value else v", "u"),
    (1, "u if value else v", "v"),
    (2, "==", "!="),
    (2, "code[1]", "code[0]"),
    (3, " and ", " or "),
    (3, "(a[0], b)", "(a[1], b)"),
    (3, "(a[0], a[1])", "(a[0], a[0])"),
    (4, "==", "!="),
    (4, "t[1]", "t[0]"),
    (5, "==", "!="),
    (5, "t[0]", "t[1]"),
    (6, "and full(g, t, h) and", "and full(g, t, h) or"),
    (6, "full(g, t, h)", "True"),
    (6, "face(g, t, b, f)", "True"),
    (7, "(a[0], a[1]) in g", "False"),
    (7, "(a[0], a[1]) in g", "True"),
    (8, "v, False", "v, True"),
    (8, "v, True", "v, False"),
    (9, "b >> a", "a >> b"),
    (9, "a < b", "a > b"),
    (10, "(1 << w)", "0"),
    (10, "sum(1 << i for i in S)", "0"),
    (11, " ** t", " ** (t + 1)"),
    (11, "n * width", "n + width"),
    (12, "<=", "<"),
    (12, "y[0]", "y[-1]"),
    (13, "==", "!="),
    (13, "y[-1]", "y[0]"),
    (14, "<=", "<"),
    (14, "<=", ">="),
    (15, "==", "!="),
    (15, "==", "<="),
    (16, "min(samples)", "max(samples)"),
    (16, "min(samples)", "u"),
    (17, "bool(samples)", "True"),
    (17, "bool(samples)", "False"),
    (17, "v, signed", "v, not signed"),
    (18, "<=", "<"),
    (18, "y[0]", "y[-1]"),
    (19, "==", "!="),
    (19, "y[-1]", "y[0]"),
    (20, " and ", " or "),
    (20, "==", "!="),
    (21, "else used[0]", "else row"),
    (21, "row if row[0]", "used[0] if row[0]"),
    (22, "empty == ()", "x2 != y"),
    (22, "empty == ()", "x2 == y"),
]


def inspect_source(data):
    need(data.isascii() and b"\r" not in data and data.endswith(b"\n"), "encoding")
    need(not data.startswith(b"#!") and max(map(len, data.splitlines())) <= 115, "layout")
    tree = ast.parse(data.decode("ascii"))
    for node in ast.walk(tree):
        need(not isinstance(node, (ast.Div, ast.Assert)), "forbidden-syntax")
        need(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float-literal")


def mutation_run(source):
    sig = set()
    lines = source.decode("ascii").splitlines()
    with tempfile.TemporaryDirectory(prefix="shd-check-") as td:
        for seq, (idx, left, right) in enumerate(CHANGES, 1):
            tag = "  # m%02d" % idx
            indices = [i for i, line in enumerate(lines) if line.endswith(tag)]
            need(len(indices) == 1, "mutation-tag")
            i = indices[0]
            need(lines[i].count(left) == 1, "ambiguous-mutation")
            alt = list(lines)
            alt[i] = alt[i].replace(left, right)
            buf = ("\n".join(alt) + "\n").encode("ascii")
            dig = hashlib.sha256(buf).hexdigest()
            need(dig not in sig and sum(x != y for x, y in zip(alt, lines)) == 1, "duplicate-mutation")
            p = pathlib.Path(td, "case_%02d.py" % seq)
            p.write_bytes(buf)
            need(p.read_bytes() == buf, "disk-mutation")
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd += ["-O"]
            r = subprocess.run(cmd + [str(p), "--child"], capture_output=True, timeout=90)
            ok = r.returncode == 3 and not r.stderr and r.stdout.startswith(b"COUNTEREXAMPLE: ")
            need(ok, "survived-or-crashed-%02d" % seq)
            sig.add(dig)
    need(len(sig) >= 40, "too-few-mutants")
    return len(sig)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    need(args in ([], ["--child"]), "unknown-option")
    if args:
        checks(True)
        print("baseline child passed")
        return
    src = pathlib.Path(__file__).read_bytes()
    inspect_source(src)
    full_counts, tr, jump, order, tournaments = checks(False)
    checks(True)
    mutants = mutation_run(src)
    print("finite graph models, (a,B), (a,B,b):", *full_counts)
    print("Rado shattering cardinalities, n=2..10:", *tr)
    print("first strict exponential wins, t=0..8, n>=2:", *jump)
    print("order (a,B,width), queries, cell hits, mixed-union errors:", *order)
    print("tournament models for n=2..4:", *tournaments)
    print("distinct physical one-line mutants rejected:", mutants)
    print("Finite regression only; no theorem, priority or external-source certification.")


if __name__ == "__main__":
    try:
        main()
    except Bad as exc:
        print("COUNTEREXAMPLE:", exc)
        sys.exit(3)
