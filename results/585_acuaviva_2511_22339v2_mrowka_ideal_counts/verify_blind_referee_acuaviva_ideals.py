"""Independent finite certificates; infinite-dimensional claims require the proof."""
import itertools as it
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import ast
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Mismatch(label)


def types(m):
    left = [(i,) for i in range(m)]  # @A1
    right = [(m + i,) for i in range(m)]  # @A2
    diag = [(i, m + i) for i in range(m)]  # @A3
    graph = [(0,)] + [(i, m + i - 1) for i in range(1, m)]  # @A4
    return [left, right, diag, graph]


def equations(d, parts):
    for part in parts:
        used = set(it.chain.from_iterable(part))
        tests = [(k, None) for k in range(d) if k not in used]  # @A5
        tests += [(k, block[0]) for block in part for k in block[1:]]  # @A6
        for inp in part:
            for pos, neg in tests:
                row = {d * pos + c: Q(1) for c in inp}  # @A7
                if neg is not None:
                    for c in inp:
                        row[d * neg + c] = Q(-1)  # @A8
                yield row


def kernel(rows, n):
    pivots = {}
    for original in rows:
        row = original.copy()
        while row:
            k = min(row)
            x = row[k]
            if k not in pivots:
                pivots[k] = {i: Q(y, x) for i, y in row.items()}
                break
            for i, y in pivots[k].items():
                v = row.get(i, 0) - x * y
                if v:
                    row[i] = v
                else:
                    row.pop(i, None)
    free = [i for i in range(n) if i not in pivots]
    for f in free:
        vec = [Q(i == f) for i in range(n)]
        for k in sorted(pivots, reverse=True):
            vec[k] = -sum(c * vec[i] for i, c in pivots[k].items() if i != k)  # @A9
        yield tuple(vec)


def toeplitz(coeff):
    m = len(coeff)
    d = 2 * m
    def entry(i, j):
        if i // m == j // m and i <= j:  # @A10
            return coeff[j - i]  # @A11
        return 0
    return tuple(entry(i, j) for i in range(d) for j in range(d))


def algebra():
    for m in range(1, 9):
        d = 2 * m
        parts = types(m)
        for t, part in enumerate(parts):
            flat = [i for b in part for i in b]
            check(all(b for b in part) and len(part) == m, "indicator rank")
            check(len(flat) == len(set(flat)) and set(flat) <= set(range(d)), "disjoint blocks")
            # Compare actual images of each half-coordinate generator to the four prescribed spaces.
            for i, block in enumerate(part):
                v = tuple(int(j in block) for j in range(d))
                u = tuple(int(j == i) for j in range(m))
                z = (0,) * m
                expected = (u + z, z + u, u + u, u + u[1:] + (0,))[t]
                check(v == expected, "four designated subspaces")
        eq = list(equations(d, parts))
        basis = list(kernel(eq, d * d))
        check(len(basis) == m, "nullity")
        candidates = [toeplitz([int(h == k) for h in range(m)]) for k in range(m)]
        for v in candidates:
            check(all(sum(c * v[i] for i, c in row.items()) == 0 for row in eq), "model inclusion")
        for v in basis:
            check(toeplitz(v[:m]) == v, "kernel upper Toeplitz")
            check(all(sum(c * v[i] for i, c in row.items()) == 0 for row in eq), "kernel substitution")
        for h, v in enumerate(candidates):
            check(v[:m] == tuple(int(k == h) for k in range(m)), "independence via top row")
        for mask in ((0, m), (m, d)):
            lo, hi = mask
            proj = tuple(int(i == j and lo <= i < hi) for i in range(d) for j in range(d))  # @A12
            diag_eq = list(equations(d, [parts[2]]))
            check(any(sum(c * proj[i] for i, c in row.items()) != 0 for row in diag_eq), "layer projection")


def rownorm(mat, d):
    return max(sum(abs(v) for v in mat[i*d:(i+1)*d]) for i in range(d))  # @B1


def metrics():
    for m in range(1, 9):
        d = 2 * m
        basis = [toeplitz(tuple(int(h == k) for h in range(m))) for k in range(m)]
        # Prove the formula symbolically for all coefficient choices, including complex:
        # each row consists of distinct coefficient slots, each with coefficient +1, and zeros.
        for i in range(d):
            slots = []
            for j in range(d):
                col = tuple(b[i*d+j] for b in basis)
                if any(col):
                    check(set(col) <= {0, 1} and sum(col) == 1, "unit label")
                    slots.append(col.index(1))
            check(len(slots) == len(set(slots)), "no duplicate coefficient")
            if i == 0:
                check(set(slots) == set(range(m)), "all labels at first row")
        for seed in range(29):
            a = tuple(Q((seed+3)*(k+1) % 17 - 8, k+seed+1) for k in range(m))
            v = toeplitz(a)
            signs = [1 if x >= 0 else -1 for x in a] * 2  # @B2
            image = [sum(v[d*i+j]*signs[j] for j in range(d)) for i in range(d)]
            goal = sum(abs(x) for x in a)  # @B3
            check(max(map(abs, image)) == goal == rownorm(v, d), "signed exact norm")


def mul(a, b):
    return tuple(sum(a[i]*b[k-i] for i in range(k+1)) for k in range(len(a)))  # @B4


def inverse(a):
    m = len(a)
    c = Q(1, a[0])  # @B5
    t = tuple(-c * x if i else 0 for i, x in enumerate(a))  # @B6
    v = (1,) + (0,) * (m-1)
    s = [0] * m
    for k in range(m):  # @B7
        s = [x+y for x, y in zip(s, v)]  # @B8
        v = mul(v, t)
    check(not any(v), "nilpotent remainder")
    return tuple(c*x for x in s)  # @B9


def units():
    for m in range(1, 9):
        one = (1,) + (0,) * (m-1)
        # Under e^2=e, e_0 is 0 or 1 over either field. If h is the first
        # positive nonzero coefficient, the linear obstruction is (2*e_0-1)*e_h.
        for h in range(1, m):
            support = {0, h}
            terms = [(i, h-i) for i in range(h+1) if i in support and h-i in support]
            check(set(terms) == {(0, h), (h, 0)}, "only mixed pairs at first positive degree")
            for e0 in (0, 1):
                check(abs(len(terms)*e0-1) == 1, "unit obstruction to idempotence")
        for k in range(1, 31):
            a = tuple(Q((-1)**(i+k)*(k+i+1), i+2) for i in range(m))
            inv = inverse(a)
            check(mul(a, inv) == one == mul(inv, a), "geometric inverse")
            # Independent coefficient convolution against vector application to backward shift.
            c = mul(a, tuple(reversed(a)))
            v = tuple(reversed(a))
            model = tuple(sum(a[j-i]*v[m-1-j] for j in range(i, m)) for i in range(m))
            check(tuple(reversed(model)) == c, "convolution independent")
            t = (0,) + a[1:]
            w = one
            for h in range(m):
                w = mul(t, w)  # @B10
            check(not any(w), "positive valuation nilpotent")


def finite():
    grand = 0
    for p in (2, 3):
        for m in range(1, 9):
            one = (1,) + (0,) * (m-1)
            zero = (0,) * m
            idems = set()
            spaces = set()
            count = 0
            for a in it.product(range(p), repeat=m):
                count += 1
                if tuple(x % p for x in mul(a, a)) == a:  # @C1
                    idems.add(a)
                h = next((i for i, x in enumerate(a) if x), m)
                # Echelon basis of all cyclic subspaces: nonzero rows a, xa, ... already
                # have distinct increasing pivots; their tails fill the coordinate flag.
                pivots = []
                w = a
                while any(w):
                    lead = next(i for i, x in enumerate(w) if x)
                    pivots.append(lead)  # @C2
                    w = (0,) + w[:-1]  # @C3
                check(pivots == list(range(h, m)), "cyclic echelon flag")
                spaces.add(tuple(pivots))
            check(idems == {zero, one}, "idempotents")
            check(count == p**m, "finite field coverage")
            canonical = {tuple(range(h, m)) for h in range(m+1)}
            check(spaces == canonical, "all cyclic ideals")
            # Every ideal is a sum of cyclic subspaces. Verify closure of the complete list under sums.
            sums = {tuple(sorted(set(x) | set(y))) for x in spaces for y in spaces}  # @C4
            check(sums == spaces and len(sums) == m+1, "all ideals")
            grand += count
    check(grand == 10350, "total enumerated elements")


def order_count(n):
    pairs = list(it.combinations(range(n), 2))
    for bits in range(1 << len(pairs)):
        rel = {(i, i) for i in range(n)}
        rel.update(x for k, x in enumerate(pairs) if (bits >> k) & 1)
        if any((i, k) not in rel for i, j in rel for k in range(n) if (j, k) in rel):  # @D1
            continue
        intervals = sorted(rel)
        upper = []
        lower = []
        for a, b in intervals:
            up = sum(1 << k for k, (c, d) in enumerate(intervals) if (c, a) in rel and (b, d) in rel)  # @D2
            down = sum(1 << k for k, (c, d) in enumerate(intervals) if (a, c) in rel and (d, b) in rel)
            upper.append(up)
            lower.append(down)
        @lru_cache(None)
        def count(s):
            if not s:
                return 1  # @D3
            k = (s & -s).bit_length()-1
            return count(s & ~upper[k]) + count(s & ~lower[k])  # @D4
        yield count((1 << len(intervals))-1)


def monoid():
    limit = 63
    gens = {3}  # @D5
    freq = []
    for n in range(1, 6):
        cs = list(order_count(n))
        freq.append(len(cs))
        check(min(cs) == 2**n, "antichain lower bound")
        gens.update(x for x in cs if x <= limit)
    check(freq == [1, 2, 7, 40, 357], "natural orders")
    reach = {1}
    for x in range(1, limit+1):
        if x in reach:
            reach.update(x*g for g in gens if x*g <= limit)  # @D6
    gaps = sorted(set(range(1, limit+1)) - reach)
    return gaps, sorted(gens)


def counting():
    gaps, gens = monoid()
    check(gaps == [7, 11, 17, 19, 21, 22, 23, 29, 31, 33, 38, 41, 43, 44,
                   46, 49, 51, 53, 55, 57, 58, 59, 61, 62, 63], "monoid gaps")
    check(gens == [2, 3, 4, 5, 8, 10, 13, 14, 16, 20, 25, 26, 28, 32, 34, 35,
                   37, 40, 42, 47, 48, 50, 52, 56], "generator list")


def style():
    raw = Path(__file__).read_bytes()
    check(raw.isascii() and raw.endswith(b"\n") and b"\r" not in raw, "source encoding")
    check(not raw.startswith(b"#!") and b"bit_" + b"count" not in raw, "source tokens")
    check(max(map(len, raw.splitlines())) <= 115, "line width")
    tree = ast.parse(raw)
    check(not any(isinstance(x, (ast.Div, ast.Assert)) for x in ast.walk(tree)), "source syntax")
    check(not any(isinstance(x, ast.Constant) and isinstance(x.value, float) for x in ast.walk(tree)),
          "source literals")


EDITS = [
    ("A1", "range(m)", "range(m-1)"),
    ("A2", "m + i", "i"),
    ("A3", "m + i", "m + (i+1) % m"),
    ("A4", "m + i - 1", "m + i"),
    ("A5", "if k not in used", "if k in used"),
    ("A6", "block[1:]", "block[2:]"),
    ("A7", "Q(1)", "Q(2)"),
    ("A8", "Q(-1)", "Q(1)"),
    ("A9", "-sum", "sum"),
    ("A10", "i <= j", "i < j"),
    ("A11", "j - i", "0"),
    ("A12", "lo <= i < hi", "0 <= i < d"),
    ("B1", "max(", "min("),
    ("B2", "else -1", "else 1"),
    ("B3", "abs(x)", "x"),
    ("B4", "range(k+1)", "range(k)"),
    ("B5", "Q(1, a[0])", "Q(1)"),
    ("B6", "-c * x", "c * x"),
    ("B7", "range(m)", "range(m-1)"),
    ("B8", "x+y", "x-y"),
    ("B9", "c*x", "x"),
    ("B10", "mul(t, w)", "mul(one, w)"),
    ("C1", "== a:", "== zero:"),
    ("C2", "append(lead)", "append(lead+1)"),
    ("C3", "w[:-1]", "(0,) * (m-1)"),
    ("C4", "set(x) | set(y)", "set(x) ^ set(y)"),
    ("D1", "(i, k) not in rel", "False"),
    ("D2", "(c, a) in rel and (b, d) in rel", "c == a and b == d"),
    ("D3", "return 1", "return 2"),
    ("D4", "count(s & ~lower[k])", "count(s & ~upper[k])"),
    ("D5", "{3}", "{7}"),
    ("D6", "x*g <= limit", "x*g < limit-4"),
]


def modes():
    return (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)


def mutations():
    raw = Path(__file__).read_text(encoding="ascii").splitlines(keepends=True)
    nob, nos, opt = modes()
    flags = (["-B"] if nob else []) + (["-S"] if nos else []) + (["-" + "O"*opt] if opt else [])
    fingerprint = ",".join(map(str, modes()))
    with tempfile.TemporaryDirectory() as temp:
        for tag, before, after in EDITS:
            positions = [i for i, line in enumerate(raw) if line.rstrip().endswith("# @" + tag)]
            check(len(positions) == 1, "mutation anchor " + tag)
            j = positions[0]
            check(raw[j].count(before) == 1, "mutation text " + tag)
            changed = raw.copy()
            changed[j] = raw[j].replace(before, after)
            check(sum(a != b for a, b in zip(changed, raw)) == 1, "physical single-line edit")
            fn = Path(temp).joinpath("mut_" + tag + ".py")
            fn.write_bytes("".join(changed).encode("ascii"))
            cmd = [sys.executable] + flags + [str(fn), "--child", fingerprint]
            run = subprocess.run(cmd, capture_output=True, timeout=20)
            ok = run.returncode == 13 and run.stdout.startswith(b"MATHEMATICAL MISMATCH: ") and not run.stderr
            check(ok, "survivor or non-mathematical exit " + tag + " " + repr((run.returncode, run.stderr[:160])))
    print("physical one-line mutants: %d/%d killed (13); child flags matched" % (len(EDITS), len(EDITS)))


def main():
    args = sys.argv[1:]
    child = len(args) == 2 and args[0] == "--child"
    if child:
        if args[1] != ",".join(map(str, modes())):
            return 17
    elif args != [] and args != ["--mutate"]:
        return 2
    if not child:
        style()
    algebra()
    metrics()
    units()
    finite()
    counting()
    if not child:
        print("m=1..8: four traces; exact rational nullities 1,2,3,4,5,6,7,8; two layer projections excluded")
        print("symbolic norm and 232 signed-rational examples; 240 rational unit inverses")
        print("F2/F3: all 10350 elements, both idempotents, cyclic spaces and their full sum closures")
        print("Prop 8.4: 407 natural orders; missing <=63:", ",".join(map(str, monoid()[0])))
        if args:
            mutations()
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Mismatch as exc:
        print("MATHEMATICAL MISMATCH: " + str(exc))
        sys.exit(13)
