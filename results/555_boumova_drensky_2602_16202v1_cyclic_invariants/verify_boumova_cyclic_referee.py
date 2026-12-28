import ast
import itertools as it
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class FailedMath(Exception):
    pass


def ck(test, label):
    if not test:
        raise FailedMath(label)


def inc(v, w, c):
    v[w] = v.get(w, 0) + c
    if not v[w]:
        del v[w]


def add(a, b, k=1):
    h = dict(a)
    for w, c in b.items():
        inc(h, w, k * c)
    return h


def mul(a, b):
    h = {}
    for w, c in a.items():
        for t, d in b.items():
            inc(h, w + t, c * d)
    return h


def move(w, p):
    return tuple(w[p.index(j)] for j in range(len(p)))


def act(h, p):
    return {move(w, p): c for w, c in h.items()}


def necklace(w):
    return {tuple((i + j) % 3 for i in w): 1 for j in range(3)}


def orbit(h, n):
    return [act(h, p) for p in it.permutations(range(n))]


def rank(rows):
    piv = {}
    for row in rows:
        r = {w: Q(c) for w, c in row.items() if c}
        while r:
            w = min(r)
            z = r[w]
            if w not in piv:
                piv[w] = {i: Q(c, z) for i, c in r.items()}
                break
            for i, c in piv[w].items():
                inc(r, i, -z * c)
    return len(piv)


def invrank(rows):
    seen = set()
    for row in rows:
        for w, c in row.items():
            t = tuple((i + 1) % 3 for i in w)
            ck(row.get(t) == c, "alphabet invariance")
        seen.add(tuple(sorted((w, c) for w, c in row.items() if w[0] == 0)))
    return rank(dict(r) for r in seen)


def group_and_ring():
    s = (1, 2, 0)
    t = (0, 2, 1)
    w = (2, 0, 1)
    ck(move(w, s) == (1, 2, 0), "oriented 3-cycle")
    ck(move(move(w, s), t) == move(w, tuple(t[i] for i in s)), "successive right places")
    a = {(0,): 2, (1,): -1}
    b = {(1,): 1}
    ck(mul(a, b) == {(0, 1): 2, (1, 1): -1}, "ordered product")
    ck(add(a, b) == {(0,): 2}, "cancellation")
    ck(rank([{0: 2, 1: 3}, {0: 4, 1: 6}, {1: Q(1, 7)}]) == 2, "rational rank")
    xy = {(0, 1): 1}
    yx = {(1, 0): 1}
    plus = add(xy, yx)
    minus = add(xy, yx, -1)
    ck([rank(orbit(h, 2)) for h in (xy, plus, minus)] == [2, 1, 1], "two letters: singletons")
    ck(rank([plus, minus]) == 2, "two letters: split pair")


def cyclic():
    u = necklace((0,))
    v = necklace((0, 1))
    a = necklace((0, 0, 1))
    b = necklace((0, 1, 1))
    s = act(v, (1, 0))
    ck(tuple(sorted(v)) == ((0, 1), (1, 2), (2, 0)), "quadratic orientation")
    ck((0, 0, 1) in a and (0, 1, 1) in b, "cubic orientation")
    plus = add(v, s)
    minus = add(v, s, -1)
    ck(act(plus, (1, 0)) == plus and add(minus, act(minus, (1, 0))) == {}, "sign lines")
    systems = (([u], [v], [a, b], []), ([u], [plus, minus], [a, b], []))
    dims = (1, 3, 9, 27)
    ds = (0, 1, 7, 27)
    inv = [None]
    deleted = [[] for _ in systems]
    for n in range(1, 5):
        inv.append([necklace((0,) + w) for w in it.product(range(3), repeat=n - 1)])
        ck(invrank(inv[n]) == dims[n - 1], "free alphabet orbits")
        drows = []
        for cut in range(1, n):
            for left in inv[cut]:
                for right in inv[n - cut]:
                    drows.extend(orbit(mul(left, right), n))
        ck(invrank(drows) == ds[n - 1], "closed product rank")
        for k, family in enumerate(systems):
            gens = [orbit(h, n) for h in family[n - 1]]
            ck(invrank(drows + sum(gens, [])) == dims[n - 1], "generation")
            for j in range(len(gens)):
                kept = sum((g for i, g in enumerate(gens) if i != j), [])
                r = invrank(drows + kept)
                ck(r < dims[n - 1], "omission must lose rank")
                deleted[k].append(r)
    ck(deleted == [[0, 1, 8, 8], [0, 2, 2, 8, 8]], "nine deletion ranks")
    return u, v, a, b


def roots(n):
    return ((1, 0), (0, 1), (-1, -1))[n % 3]


def scaled(z, k):
    return (k * z[0], k * z[1])


def zadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def zmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0] - x[1] * y[1])


def sym(f, perms):
    h = {}
    for p in perms:
        h = add(h, act(f, p))
    return h


def fourier(u, v, a, b):
    ck(zadd(zadd(roots(0), roots(1)), roots(2)) == (0, 0), "minimal polynomial")
    ck(zmul(roots(2), roots(2)) == roots(1), "reduction of fourth power")
    sid = (0, 1, 2)
    t23 = (0, 2, 1)
    t13 = (2, 1, 0)
    t12 = (1, 0, 2)
    sa = sym(a, (sid, t23, t13))
    printed = sym(b, (sid, t23, t13))
    repaired = sym(b, (sid, t12, t13))
    ck(printed[(0, 1, 1)] == 2 and (1, 0, 1) not in printed, "printed double and omission")
    for sign in (-1, 1):
        ca = zadd(roots(sign), (-1, 0))
        cb = zadd(roots(2 * sign), (-1, 0))
        for version, sb in enumerate((printed, repaired)):
            bad = set()
            for w in it.product(range(3), repeat=3):
                rhs = zadd(roots(0), zadd(scaled(ca, sa.get(w, 0)), scaled(cb, sb.get(w, 0))))
                if rhs != roots(sign * sum(w)):
                    bad.add(w)
            ck(len(bad) == (6, 0)[version], "cubics all coefficients")
        for i, j in it.product(range(3), repeat=2):
            d = (i, j)
            rhs = zadd((1, 0), zadd(scaled(ca, act(v, (1, 0)).get(d, 0)), scaled(cb, v.get(d, 0))))
            if sign == -1:
                ck(rhs == roots(j - i), "original quadratic expansion")
    coeff = []
    for f in (a, b):
        row = []
        for sign in (1, -1):
            z = (0, 0)
            for w, c in f.items():
                z = zadd(z, scaled(roots(sign * sum(w)), c))
            row.append(tuple(Q(t, 27) for t in z))
        coeff.append(row)
    for row, exps in zip(coeff, ((1, 2), (2, 1))):
        ck([scaled(z, 9) for z in row] == [roots(i) for i in exps], "descent coefficient rows")
    det = zadd(zmul(coeff[0][0], coeff[1][1]), scaled(zmul(coeff[0][1], coeff[1][0]), -1))
    ck(scaled(det, 81) == (-1, -2), "determinant over cyclotomic field")


def zero_free_tree():
    frontier = {()}
    atoms = set()
    sizes = []
    while frontier:
        sizes.append(len(frontier))
        ck(len(sizes) < 5, "zero-free branch did not die")
        nxt = set()
        for w in frontier:
            for r in range(w[-1] if w else 0, 3):
                t = w + (r,)
                splits = (c for k in range(1, len(t)) for c in it.combinations(t, k))
                if any(sum(c) % 3 == 0 for c in splits):
                    continue
                if sum(t) % 3 == 0:
                    atoms.add(t)
                else:
                    nxt.add(t)
        frontier = nxt
    ck(sizes == [1, 2, 2], "zero-free frontier")
    ck(atoms == {(0,), (1, 2), (1, 1, 1), (2, 2, 2)}, "terminal multiset atoms")


def intervals(types, lo, hi):
    lower = max(((m + f - 1) // f for f, m in types), default=0)
    upper = sum(m for f, m in types)
    ck((lower, upper) == (lo, hi), "endpoints")
    boxes = [[] for j in range(lo)]
    for i, (f, m) in enumerate(types):
        for j in range(m):
            boxes[j // f].append((i, j, j % f))
    dims = sum(f * m for f, m in types)
    for count in range(lo, hi + 1):
        ck(len(boxes) == count and all(boxes), "box occupancy")
        blocks = []
        for box in boxes:
            rows = []
            for i, (f, m) in enumerate(types):
                for s, t in it.product(range(f), repeat=2):
                    rows.append({(i, j, t): 1 for h, j, r in box if h == i and r == s})
            blocks.append(rows)
        ck(rank(sum(blocks, [])) == dims, "matrix units full span")
        for j, box in enumerate(boxes):
            after = rank(sum(blocks[:j] + blocks[j + 1:], []))
            loss = sum(types[i][0] for i, _, _ in box)
            ck(after == dims - loss and loss > 0, "no inter-box recovery")
        if count != hi:
            k = next(i for i, b in enumerate(boxes) if len(b) > 1)
            boxes.append([boxes[k].pop()])
    return hi - lo + 1


def check_diagonal():
    # Two isomorphic two-dimensional simples. The same matrix acts on both.
    def orbit_rank(x, y):
        rows = []
        for s, t in it.product(range(2), repeat=2):
            rows.append({(0, t): x[s], (1, t): y[s]})
        return rank(rows)

    ck(orbit_rank((1, 0), (1, 0)) == 2, "diagonal copies do not separate")
    ck(orbit_rank((1, 0), (0, 1)) == 4, "independent rows do separate")


def maths():
    check_diagonal()
    group_and_ring()
    zero_free_tree()
    cases = [((), 0, 0), (((1, 2),), 2, 2), (((3, 1),), 1, 1), (((2, 5),), 3, 5),
             (((1, 1), (1, 1)), 1, 2), (((2, 5), (3, 4), (1, 2)), 3, 11),
             (((3, 2), (2, 4)), 2, 6), (((1, 4), (4, 3)), 4, 7)]
    ck(sum(intervals(*case) for case in cases) == 26, "interval count")
    fourier(*cyclic())


# Physical edits: each target is a unique complete stripped production line.
EDITS = [
    ("v[w] = v.get(w, 0) + c", "v[w] = v.get(w, 0) - c"),
    ("inc(h, w, k * c)", "inc(h, w, c)"),
    ("inc(h, w + t, c * d)", "inc(h, t + w, c * d)"),
    ("return tuple(w[p.index(j)] for j in range(len(p)))", "return tuple(w[p[j]] for j in range(len(p)))"),
    ("return {move(w, p): c for w, c in h.items()}", "return dict(h)"),
    ("return {tuple((i + j) % 3 for i in w): 1 for j in range(3)}",
     "return {tuple((i + j) % 3 for i in w): 1 for j in range(2)}"),
    ("return [act(h, p) for p in it.permutations(range(n))]", "return [h]"),
    ("return len(piv)", "return len(piv) + 1"),
    ("u = necklace((0,))", "u = {}"),
    ("v = necklace((0, 1))", "v = necklace((0, 2))"),
    ("a = necklace((0, 0, 1))", "a = necklace((0, 0, 2))"),
    ("b = necklace((0, 1, 1))", "b = necklace((0, 0, 1))"),
    ("s = act(v, (1, 0))", "s = dict(v)"),
    ("plus = add(v, s)", "plus = add(v, s, -1)"),
    ("minus = add(v, s, -1)", "minus = add(v, s)"),
    ("for cut in range(1, n):", "for cut in range(1, n - 1):"),
    ("drows.extend(orbit(mul(left, right), n))", "drows.append(mul(left, right))"),
    ("kept = sum((g for i, g in enumerate(gens) if i != j), [])", "kept = sum(gens, [])"),
    ("return ((1, 0), (0, 1), (-1, -1))[n % 3]", "return ((1, 0), (0, 1), (1, 1))[n % 3]"),
    ("return (k * z[0], k * z[1])", "return (k * z[0], z[1])"),
    ("return (x[0] + y[0], x[1] + y[1])", "return (x[0] + y[0], x[1] - y[1])"),
    ("return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0] - x[1] * y[1])",
     "return (x[0] * y[0] + x[1] * y[1], x[0] * y[1] + x[1] * y[0] - x[1] * y[1])"),
    ("sa = sym(a, (sid, t23, t13))", "sa = sym(a, (sid, t12, t13))"),
    ("printed = sym(b, (sid, t23, t13))", "printed = sym(b, (sid, t12, t13))"),
    ("repaired = sym(b, (sid, t12, t13))", "repaired = sym(b, (sid, t23, t13))"),
    ("ca = zadd(roots(sign), (-1, 0))", "ca = roots(sign)"),
    ("cb = zadd(roots(2 * sign), (-1, 0))", "cb = zadd(roots(sign), (-1, 0))"),
    ("row.append(tuple(Q(t, 27) for t in z))", "row.append(tuple(Q(t, 9) for t in z))"),
    ("for sign in (1, -1):", "for sign in (1, 1):"),
    ("if sum(t) % 3 == 0:", "if sum(t) % 2 == 0:"),
    ("if any(sum(c) % 3 == 0 for c in splits):", "if any(sum(c) % 2 == 0 for c in splits):"),
    ("nxt.add(t)", "nxt.add(w)"),
    ("for r in range(w[-1] if w else 0, 3):", "for r in range(w[-1] if w else 1, 3):"),
    ("lower = max(((m + f - 1) // f for f, m in types), default=0)",
     "lower = max((m // f for f, m in types), default=0)"),
    ("upper = sum(m for f, m in types)", "upper = max((m for f, m in types), default=0)"),
    ("boxes[j // f].append((i, j, j % f))", "boxes[j // f].append((i, j, 0))"),
    ("dims = sum(f * m for f, m in types)", "dims = sum(m for f, m in types)"),
    ("rows.append({(i, j, t): 1 for h, j, r in box if h == i and r == s})",
     "rows.append({(i, j, t): 1 for h, j, r in box if h == i and r == t})"),
    ("loss = sum(types[i][0] for i, _, _ in box)", "loss = len(box)"),
    ("boxes.append([boxes[k].pop()])", "boxes.append([boxes[k][-1]])"),
]


def style(raw):
    raw.decode("ascii")
    tree = ast.parse(raw)
    nodes = list(ast.walk(tree))
    if any(isinstance(n, (ast.Div, ast.Assert)) for n in nodes):
        raise RuntimeError("forbidden syntax")
    if any(isinstance(n, ast.Constant) and isinstance(n.value, (float, complex)) for n in nodes):
        raise RuntimeError("not integer or rational")
    if b"\r" in raw or not raw.endswith(b"\n") or raw.startswith(b"#!") or max(map(len, raw.splitlines())) > 115:
        raise RuntimeError("invalid source format")


def flagstamp():
    return "%d:%d:%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def run():
    maths()
    if len(sys.argv) == 2 and sys.argv[1] == "--child":
        print("SURVIVED " + flagstamp())
        return
    raw = Path(__file__).read_bytes()
    style(raw)
    body, tail = raw.decode("ascii").split("# Physical edits:", 1)
    lines = body.splitlines(keepends=True)
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags += ["-O"] * sys.flags.optimize
    if len(EDITS) < 30 or len(set(a for a, b in EDITS)) != len(EDITS):
        raise RuntimeError("bad mutation plan")
    with tempfile.TemporaryDirectory() as td:
        for h, (old, new) in enumerate(EDITS):
            hits = [i for i, line in enumerate(lines) if line.strip() == old]
            if len(hits) != 1 or new == old:
                raise RuntimeError("non-unique or idle edit: %s" % old)
            copy = lines[:]
            i = hits[0]
            copy[i] = copy[i].replace(old, new)
            program = ("".join(copy) + "# Physical edits:" + tail).encode("ascii")
            if sum(a != b for a, b in zip(raw.splitlines(), program.splitlines())) != 1:
                raise RuntimeError("not a single line")
            script = Path(td, "m%02d.py" % (h + 1))
            script.write_bytes(program)
            argv = [sys.executable, *flags, str(script), "--child"]
            child = subprocess.run(argv, capture_output=True, timeout=90)
            mark = ("MATH-REJECT " + flagstamp() + " ").encode("ascii")
            if child.returncode != 44 or child.stderr or not child.stdout.startswith(mark):
                raise RuntimeError("bad mutant %d: %r %r" % (h + 1, child.stdout[:120], child.stderr[:160]))
    print("F=1,3,9,27 D=0,1,7,27; deletion ranks 0,1,8,8 / 0,2,2,8,8")
    print("Eisenstein field: 2 x 27 cubic words; printed 6 mismatches each; corrected 0")
    print("zero-free frontier 1,2,2,0; 4 atoms; boxes: 8 modules, 26 sizes")
    print("PASS: %d physical one-line mutants rejected mathematically; empty child stderr" % len(EDITS))


if __name__ == "__main__":
    try:
        run()
    except FailedMath as exc:
        print("MATH-REJECT " + flagstamp() + " " + str(exc))
        sys.exit(44)
