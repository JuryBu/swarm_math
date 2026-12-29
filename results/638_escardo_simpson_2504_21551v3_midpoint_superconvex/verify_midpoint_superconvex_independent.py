"""Independent exact referee checks. Python >=3.9; no network, files or dependencies.
The string below is the executable mathematical kernel, not a table of verdicts.
The same test suite runs on each single-source-line variant; only a failed equality
or inequality counts as detection. Finite probes do not prove infinite statements.
"""
from fractions import Fraction as Q
from functools import reduce
from itertools import product
from operator import or_
import sys


KERNEL = """
def probability(a):
    return all(t >= 0 for t in a) and sum(a) == 1

def point(n, k):
    return tuple(int(i == k) for i in range(n))

def flatten(a, rows):
    return tuple(sum(t * b for t, b in zip(a, col)) for col in zip(*rows))

def push(a, labels, n):
    return tuple(sum(t for t, lab in zip(a, labels) if lab == k) for k in range(n))

def arith(a, xs):
    live = [(t, x) for t, x in zip(a, xs) if t > 0]
    if any(x is None for t, x in live):
        return None
    return tuple(sum(t * x[k] for t, x in live) for k in range(len(live[0][1])))

def support_join(a, xs):
    return reduce(or_, (x for t, x in zip(a, xs) if t > 0), 0)

def raw_join(a, xs):
    return reduce(or_, xs, 0)

def tree(xs):
    if len(xs) == 1:
        return xs[0]
    k = len(xs) // 2
    return tree(xs[:k]) | tree(xs[k:])

def rowsplit(a, j):
    n = 2
    while n * a[j] < 1:
        n *= 2
    q = tuple((n * t - int(i == j)) * Q(1, n - 1) for i, t in enumerate(a))
    return n, q

def group(v, tags, bins, dim):
    return tuple(tuple(sum(x[k] for j, x in enumerate(v) if tags[j] == b)
                       for k in range(dim)) for b in range(bins))

def weighted_spike(n):
    w = Q(1, 2 ** n)
    amp = 2 ** n
    return w, amp, w * amp

def diagonal(kind, n):
    if kind == "growing":
        return Q(n)
    if kind == "level":
        return Q(1)
    return Q(1, n)

def uniform_prefix_tail(kind, m, scale):
    if scale == 0:
        return Q(0)
    if kind == "growing":
        return None
    return scale * diagonal(kind, m + 1)

def beyond(f):
    return max(f, default=0) + 1

def harmonic_block(h):
    lo = 2 ** h
    hi = 2 * lo
    return sum((Q(1, n) for n in range(lo + 1, hi + 1)), Q(0))

def ray_tail(m, norm):
    return norm * Q(1, 2 ** m)

def grouping_budget(eps, h):
    return eps * Q(1, 2), eps * Q(1, 2 * (h + 1))
"""


class Mismatch(Exception):
    pass


def check(label, ok):
    if not ok:
        raise Mismatch(label)


def same(label, got, want):
    check(label, got == want)


def kernel(source):
    # Wrapping plain functions as static methods avoids a receiver argument.
    ns = {"Q": Q, "or_": or_, "reduce": reduce}
    exec(compile(source, "<barycentric kernels>", "exec"), ns)
    class Box:
        pass
    box = Box()
    for name, obj in ns.items():
        if callable(obj):
            setattr(box, name, obj)
    return box


def laws(m):
    same("probability", [m.probability(a) for a in [(), (1,), (2, -1), (0, 0), (1, 0), (1, 1)]],
         [False, True, False, False, True, False])
    a = (Q(1, 3), Q(2, 3))
    rows = ((0, 1, 0), (Q(1, 4), 0, Q(3, 4)))
    same("columns", m.flatten(a, rows), (Q(1, 6), Q(1, 3), Q(1, 2)))
    same("push collision", m.push((Q(1, 6), Q(1, 3), Q(1, 2)), (1, 0, 1), 3),
         (Q(1, 3), Q(2, 3), 0))
    same("unit", m.point(3, 1), (0, 1, 0))
    same("barycentre", m.arith(a, ((3, 6), (6, 0))), (5, 2))
    same("inactive dagger", m.arith((1, 0), ((7, 2), None)), (7, 2))
    same("active dagger", m.arith(a, ((2, 2), None)), None)
    same("join masks", m.support_join((0, Q(1, 2), Q(1, 2)), (4, 1, 2)), 3)
    same("raw masks", m.raw_join((1, 0), (1, 2)), 3)
    same("tree", m.tree((1, 0, 2, 4)), 7)
    for weights, j, goal, qr in [((1, 0), 0, 2, (1, 0)),
                                 ((Q(1, 8), Q(7, 8)), 0, 8, (0, 1)),
                                 ((Q(1, 3), Q(2, 3)), 0, 4, (Q(1, 9), Q(8, 9)))]:
        n, residual = m.rowsplit(weights, j)
        same("minimal proper dyadic", n, goal)
        same("residual weights", residual, qr)
    v = ((1, 3), (4, 2), (0, 0), (2, 5))
    same("empty blocks", m.group(v, (0, 2, 0, 2), 4, 2), ((1, 3), (0, 0), (6, 7), (0, 0)))
    same("no terms", m.group((), (), 2, 2), ((0, 0), (0, 0)))
    same("no blocks", m.group((), (), 0, 2), ())
    for n in range(1, 16):
        w, amp, product_ = m.weighted_spike(n)
        same("geometric coefficient", w * (1 << n), 1)
        same("individual bounded input", amp, 1 << n)
        same("cell contribution", product_, 1)
        same("unbounded finite coordinates", m.diagonal("growing", n), n)
        same("constant total", m.diagonal("level", n), 1)
        same("harmonic coordinate", m.diagonal("decay", n) * n, 1)
    for k in [0, 1, 7, 28]:
        for scale in [0, Q(1, 9), 5]:
            same("growing tail", m.uniform_prefix_tail("growing", k, scale), None if scale else 0)
            same("level tail", m.uniform_prefix_tail("level", k, scale), scale)
            same("decay tail", (k + 1) * m.uniform_prefix_tail("decay", k, scale), scale)
            same("fixed-vector infinite row tail", m.ray_tail(k, scale) * (1 << k), scale)
    for f in [(), (1,), (1, 2, 3), (37, 9, 299)]:
        t = m.beyond(f)
        check("finite exclusion", t >= 1 and all(t > n for n in f))
        same("cofinal witness", m.diagonal("level", t), 1)
    for h in range(7):
        mass = m.harmonic_block(h)
        expected = sum((Q(1, 2 ** h + j) for j in range(1, 2 ** h + 1)), Q(0))
        same("harmonic dyadic shell", mass, expected)
        check("harmonic divergence certificate", 2 * mass >= 1)
    for h in [0, 1, 5, 15]:
        e = Q(7, 13)
        outside, inside = m.grouping_budget(e, h)
        same("outer allocation", 2 * outside, e)
        same("inner allocation", 2 * (h + 1) * inside, e)
        check("strict budget, including no block", outside + h * inside < e)


    # Exact row/column rectangles: split every spike into infinitely many
    # geometric pieces indexed by r>=1. Summing all omitted rows gives
    # the fixed-column tail 2^-R; omitting all but finitely many columns
    # leaves a whole spike. Rectangular finite probes check the identities.
    for n, r in product(range(1, 10), repeat=2):
        geometric = [m.weighted_spike(j)[0] for j in range(1, r + 1)]
        wn, xn, _ = m.weighted_spike(n)
        part = sum(wr * wn * xn for wr in geometric)
        same("split single-column conservation", part + m.ray_tail(r, 1), 1)
        # Row r has disjoint column spikes of height 2^-r and hence fails U.
        row_amp = geometric[-1] * wn * xn
        same("all active inner rows fail U", row_amp, m.uniform_prefix_tail("level", n, geometric[-1]))
        check("positive row failure", row_amp > 0)
    # With deterministic singleton rows each row instead passes U, while
    # the outer e_n family still fails. Truncating must not certify U.
    for h in range(1, 9):
        zeroes = (Q(0),) * h
        spike = zeroes + (Q(1),)
        same("singleton row is ordinary", m.arith((1,), (spike,)), spike)
        same("outer fails after any prefix", m.uniform_prefix_tail("level", h, 1), 1)
    # An infinite geometric decomposition of the zero vector is harmless.
    same("zero column norm", m.ray_tail(7, 0), 0)
    # For the harmonic-norm example use an explicit prefix for epsilon = 1/d.
    for d in [1, 7, 13, 257]:
        check("uniform but not absolutely norm-summable", m.uniform_prefix_tail("decay", d, 1) < Q(1, d))


def exhaust(m):
    grid = [(Q(k, 3), Q(3 - k, 3)) for k in range(4)]
    pts = [None, (0, 3), (6, 0)]
    tally = 0
    for a in grid:
        for r, s in product(grid, repeat=2):
            col = m.flatten(a, (r, s))
            same("normalization", sum(col), 1)
            for xs in product(pts, repeat=2):
                left = m.arith(a, (m.arith(r, xs), m.arith(s, xs)))
                right = m.arith(col, xs)
                same("ordinary or absorbing flatten", left, right)
                # Direct independent cell path, not composed barycentres.
                cells = [(a[i] * (r, s)[i][j], xs[j]) for i, j in product(range(2), repeat=2)]
                active = [(w, x) for w, x in cells if w]
                val = None
                if all(x is not None for w, x in active):
                    val = tuple(sum(w * x[k] for w, x in active) for k in range(2))
                same("direct path", left, val)
                tally += 1
            for xs in product(range(2), repeat=2):
                for op in [m.support_join, m.raw_join]:
                    same("matrix over two-element chain", op(a, (op(r, xs), op(s, xs))), op(col, xs))
    for k in range(2):
        for xs in product(pts, repeat=2):
            same("full projection", m.arith(m.point(2, k), xs), xs[k])
    for x in range(2):
        same("weak singleton", m.raw_join((1,), (x,)), x)
    strict = m.support_join((1, 0), (0, 1))
    leaky = m.raw_join((1, 0), (0, 1))
    fair = (Q(1, 2), Q(1, 2))
    for x, y in product(range(2), repeat=2):
        same("common midpoint", (m.raw_join(fair, (x, y)), m.support_join(fair, (x, y))), (x | y, x | y))
    same("different projection", (strict, leaky), (0, 1))
    for labels in product(range(3), repeat=2):
        for xs in product(pts, repeat=3):
            for a in grid:
                same("pushforward arbitrary map", m.arith(a, tuple(xs[i] for i in labels)),
                     m.arith(m.push(a, labels, 3), xs))
    # Powerset of a 3-point space: a non-chain; independent bit tests give the least upper bound.
    for a in grid + [(Q(1, 5), Q(4, 5))]:
        for xs in product(range(8), repeat=2):
            z = m.support_join(a, xs)
            bounds = [u for u in range(8) if all(not (x & ~u) for p, x in zip(a, xs) if p)]
            choices = [u for u in bounds if all(not (u & ~v) for v in bounds)]
            same("unique least bound", choices, [z])
            for u in range(8):
                same("coin exchange", m.support_join(a, tuple(x | u for x in xs)), z | u)
            for j, p in enumerate(a):
                if p:
                    n, q = m.rowsplit(a, j)
                    both = (m.point(2, j),) + (q,) * (n - 1)
                    same("convex split", m.flatten((Q(1, n),) * n, both), a)
                    same("exposed leaf", m.tree(tuple(m.support_join(b, xs) for b in both)), z)
    for w, x, y, z in product(pts, repeat=4):
        def mid(left, right):
            return m.arith((Q(1, 2),) * 2, (left, right))
        same("medial", mid(mid(w, x), mid(y, z)), mid(mid(w, y), mid(x, z)))
        same("commutative", mid(w, x), mid(x, w))
        same("idempotent", mid(w, w), w)
    same("noncancellation", mid(pts[1], None), mid(pts[2], None))
    left = mid(mid(pts[1], pts[1]), pts[2])
    check("ordinary midpoint not associative", left != mid(pts[1], mid(pts[1], pts[2])))
    return tally


# Each pair changes one expression on one line of actual evaluated kernel code;
# uniqueness and line distance are checked before every independent run.
EDITS = [
    ("all(t >= 0", "all(t > 0"),
    ("sum(a) == 1", "sum(a) >= 1"),
    ("int(i == k)", "int(i != k)"),
    ("sum(t * b for", "sum(t + b for"),
    ("zip(*rows)", "rows"),
    ("if lab == k", "if lab != k"),
    ("if t > 0]", "if t >= 0]"),
    ("if any(x is None", "if any(x is not None"),
    ("sum(t * x[k]", "sum(t + x[k]"),
    ("if t > 0), 0)", "if t >= 0), 0)"),
    ("or_, xs, 0", "or_, xs[:1], 0"),
    ("return xs[0]", "return xs[0] | 1"),
    ("| tree(xs[k:])", "& tree(xs[k:])"),
    ("n = 2", "n = 3"),
    ("n * a[j] < 1", "n < a[j]"),
    ("n *= 2", "n *= 3"),
    ("int(i == j)", "int(i != j)"),
    ("Q(1, n - 1)", "Q(1, n + 1)"),
    ("if tags[j] == b", "if tags[j] != b"),
    ("x[k] for j, x", "x[0] for j, x"),
    ("w = Q(1, 2 ** n)", "w = Q(1, 3 ** n)"),
    ("amp = 2 ** n", "amp = 1 + 2 ** n"),
    ("w * amp", "w + amp"),
    ("return Q(n)", "return Q(1)"),
    ("return Q(1)\n", "return Q(0)\n"),
    ("return Q(1, n)\n", "return Q(1, n + 1)\n"),
    ("if scale == 0:", "if scale == 1:"),
    ("kind, m + 1)", "kind, m + 2)"),
    ("return scale * diagonal", "return diagonal"),
    ("default=0) + 1", "default=0)"),
    ("hi = 2 * lo", "hi = 2 * lo - 1"),
    ("range(lo + 1, hi + 1)", "range(lo, hi)"),
    ("norm * Q(1, 2 ** m)", "norm * Q(1, 3 ** m)"),
    ("return eps * Q(1, 2),", "return eps * Q(1, 3),"),
    ("2 * (h + 1))", "2 * (h + 2))"),
]


def run(src):
    m = kernel(src)
    laws(m)
    return exhaust(m)


def main():
    for pipe in [sys.stdout, sys.stderr]:
        pipe.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] not in [[], ["--mutate"]]:
        raise SystemExit("usage: python verifier.py [--mutate]")
    tested = run(KERNEL)
    print("PASS: exact rational laws; %d matrix/argument triples; symbolic diagonal/ray witnesses" % tested)
    if sys.argv[1:]:
        for n, (old, new) in enumerate(EDITS, 1):
            if KERNEL.count(old) != 1:
                raise RuntimeError("ambiguous mutation %d" % n)
            src = KERNEL.replace(old, new)
            a, b = KERNEL.splitlines(), src.splitlines()
            if len(a) != len(b) or sum(x != y for x, y in zip(a, b)) != 1:
                raise RuntimeError("not a single line: %d" % n)
            try:
                run(src)
            except Mismatch:
                continue
            raise RuntimeError("surviving mutation %d" % n)
        print("PASS: %d/%d single-line mathematical mutants rejected by checked predicates" %
              (len(EDITS), len(EDITS)))


if __name__ == "__main__":
    main()
