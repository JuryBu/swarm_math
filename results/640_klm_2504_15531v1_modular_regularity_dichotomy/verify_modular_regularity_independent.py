"""Independent finite certificates for a fixed-scale Nakano modular; not a proof by enumeration."""

from fractions import Fraction as F
from itertools import product
import sys


KERNEL = '''def rho(xs, ps):
    return sum(abs(x) ** p for x, p in zip(xs, ps))

def dilate(xs, r):
    return tuple(x * r for x in xs)

def threshold(e, p):
    return e ** max(p)

def feasible(xs, p, t):
    return rho(dilate(xs, F(1, t)), p) <= 1

def dbl_ceiling(p):
    return 2 ** max(p)

def words(length):
    if not length:
        return [""]
    return [w + c for w in words(length - 1) for c in "01"]

def rectangles(depth):
    out = []
    for level in range(depth + 1):
        for l in range(level + 1):
            out.extend((u, v) for u in words(l) for v in words(level - l))
    return out

def member(x, w):
    return all(((x >> i) & 1) == int(c) for i, c in enumerate(w))

def code(s, t, u, v):
    return F(int(member(s, u)) + int(member(t, v)), 2)

def sparse(ps, count):
    ind = []
    for pos, p in enumerate(ps):
        if p >= len(ind) + 1:
            ind.append(pos)
        if len(ind) == count:
            break
    return ind

def ambient(s, t, rects, inds, size):
    arr = [F(0)] * size
    for n, (u, v) in zip(inds, rects):
        arr[n] = code(s, t, u, v)
    return arr

def geom(m):
    return F(1, 2 ** m)

def extend(w, prior):
    last = max(prior, len(w)) + 1
    prefix = sum(int(c) << i for i, c in enumerate(w))
    point = prefix | (1 << (last - 1))
    return point, last

def match(rects):
    a = b = 0
    out = []
    for u, v in rects:
        s, a = extend(u, a)
        t, b = extend(v, b)
        out.append((s, t))
    return out
'''


class Rejected(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Rejected(label)


def oracle_rho(xs, ps):
    # Do not call the kernel or use its power-sum expression.
    z = F(0)
    for value, p in zip(xs, ps):
        t = F(1)
        for i in range(p):
            t *= abs(value)
        z += t
    return z


def axis_text(value, depth):
    return bin(value)[2:][::-1].ljust(depth, "0")


def bounded(ns):
    mg = ns["rho"]
    grid = [F(i, 4) for i in range(-3, 4)]
    radii = [F(1, 4), F(1, 2), F(3, 4)]
    hits = [0, 0, 0]
    for ps in product((1, 2, 3, 4), repeat=2):
        P = max(ps)
        need(ns["dbl_ceiling"](ps) == (1 << P), "sharp doubling factor")
        for eps in radii:
            need(ns["threshold"](eps, ps) == eps ** P, "small modular radius")
        for xs in product(grid, repeat=2):
            r = mg(xs, ps)
            need(r == oracle_rho(xs, ps), "unweighted signed power sum")
            doubled = ns["dilate"](xs, 2)
            need(doubled == tuple(x + x for x in xs), "actual doubling")
            need(mg(doubled, ps) <= ns["dbl_ceiling"](ps) * r, "doubling estimate")
            for e in radii:
                den = e.denominator
                num = e.numerator
                scaled = tuple(x * F(den, num) for x in xs)
                r_scaled = oracle_rho(scaled, ps)
                need(ns["feasible"](xs, ps, e) == (r_scaled <= 1), "Luxemburg feasibility")
                if r < ns["threshold"](e, ps):
                    hits[0] += 1
                    need(r_scaled < 1 and ns["feasible"](xs, ps, e), "modular implies small gauge")
                # On finite support, the scale function is continuous and strictly decreasing for xs != 0.
                # Thus a strict feasible interior is exactly norm < e. Also test the rational witness t < e.
                if r_scaled < 1:
                    hits[1] += 1
                    need(r < e, "small gauge implies small modular")
                t = e * F(2, 3)
                if ns["feasible"](xs, ps, t):
                    hits[2] += 1
                    need(r <= t < e, "convexity at rational feasible scale")
    need(min(hits) > 0, "nonvacuity")
    return hits


def finite_geometry(ns):
    R = ns["rectangles"](4)
    # Independently generate words using tuples and sort all pairs by the specification.
    words = ["".join(w) for n in range(5) for w in product("01", repeat=n)]
    canon = sorted(((u, v) for u in words for v in words if len(u) + len(v) <= 4),
                   key=lambda h: (len(h[0]) + len(h[1]), len(h[0]), h))
    need(R == canon and len(R) == 129, "distinct ordered cylinder pairs including empty")
    for l in range(5):
        need(ns["words"](l) == [w for w in words if len(w) == l], "lexical words")
    for s in range(8):
        for u in words:
            need(ns["member"](s, u) == axis_text(s, 4).startswith(u), "clopen cylinder")
    # Long intervening runs with exponent 1; indices in this finite array are zero based, j starts at 1.
    ps = [1, 1, 1]
    for j in range(2, len(R) + 1):
        ps.extend((1, 1, j))
    I = ns["sparse"](ps, len(R))
    expected = [0] + list(range(5, len(ps), 3))
    need(I == expected and len(set(I)) == len(R), "sparse increasing eligible subsequence")
    need(ns["sparse"]([2, 2, 99], 2) == [0, 1], "stop after requested indices")
    need(ns["sparse"]([1, 5, 1], 2) == [0, 1], "above-threshold exponent")
    exps = [ps[n] for n in I]
    pts = list(product(range(4), repeat=2))
    codes = {}
    pos = {rec: j for j, rec in enumerate(R)}
    half = F(1, 2)
    for m in range(len(R) + 1):
        need(ns["geom"](m) == F(1, 1 << m), "geometric tail envelope")
    for s, t in pts:
        arr = ns["ambient"](s, t, R, I, len(ps))
        truth = [F(0)] * len(ps)
        for j, (u, v) in enumerate(R):
            flags = (axis_text(s, 4).startswith(u), axis_text(t, 4).startswith(v))
            truth[I[j]] = (F(0), half, F(1))[sum(flags)]
        need(arr == truth, "full coordinate code including off-support")
        vals = tuple(arr[n] for n in I)
        codes[s, t] = vals
        need(sum((val * half) ** p for val, p in zip(vals, exps)) <= 1, "membership at half scale")
    need(len(set(codes.values())) == len(pts), "injectivity")
    checks = [0, 0]
    for (s, t), (a, b) in product(pts, repeat=2):
        A, B = codes[s, t], codes[a, b]
        if s != a:
            u = axis_text(s, 2)[:2]
            need(A[pos[u, ""]] != B[pos[u, ""]], "first-axis recovery")
        if t != b:
            v = axis_text(t, 2)[:2]
            need(A[pos["", v]] != B[pos["", v]], "second-axis recovery")
        if s != a and t != b:
            j = pos[axis_text(s, 2)[:2], axis_text(t, 2)[:2]]
            need(A[j] - B[j] == 1 and (A[j] - B[j]) ** exps[j] == 1, "two-axis obstruction")
            checks[1] += 1
        elif (s, t) != (a, b):
            delta = [abs(x - y) for x, y in zip(A, B)]
            need(set(delta) <= {0, half}, "one-axis differences")
            first = next(j for j, d in enumerate(delta) if d)
            total = sum(d ** p for d, p in zip(delta, exps))
            need(0 < total <= ns["geom"](first), "tail after maximal stabilized prefix")
            checks[0] += 1
    return R, checks


def matching(ns, R):
    for w in ("", "001", "10", "00000", "1001"):
        for prior in (0, 1, 2, 7, 15):
            x, n = ns["extend"](w, prior)
            expected = w.ljust(max(len(w), prior), "0") + "1"
            need(n == len(expected) and x == int(expected[::-1], 2), "least fresh terminal one")
    D = ns["match"](R)
    need(len(D) == len(R), "matching cardinality")
    for k in (0, 1):
        axis = [z[k] for z in D]
        need(0 not in axis and len(set(axis)) == len(D), "nonzero distinct sections")
    for (s, t), (u, v) in zip(D, R):
        need(axis_text(s, len(u)).startswith(u) and axis_text(t, len(v)).startswith(v), "hits own rectangle")
    for u, v in R:
        need(any(ns["member"](s, u) and ns["member"](t, v) for s, t in D), "rectangle density")


def run(kernel):
    ns = {"F": F}
    exec(compile(kernel, "<certificate kernel>", "exec"), ns)
    # Cheap tests first so mutation scans stay fast.
    R, checks = finite_geometry(ns)
    matching(ns, R)
    hits = bounded(ns)
    return len(R), checks, hits


# Each triple replaces exactly one token sequence on exactly one kernel line.
# Rejection is credited only to a mathematical check, never to a crash/compile failure.
MUTATIONS = [
    ("signed modular", "abs(x) ** p", "x ** p"),
    ("wrong exponent", "abs(x) ** p", "abs(x) ** (p + 1)"),
    ("weight added", "abs(x) ** p", "F(1, p) * abs(x) ** p"),
    ("coordinate omitted", "zip(xs, ps)", "zip(xs[1:], ps[1:])"),
    ("wrong dilation", "x * r", "x + r"),
    ("opposite dilation", "x * r", "-x * r"),
    ("missing dilation", "x * r", "x"),
    ("minimum exponent", "e ** max(p)", "e ** min(p)"),
    ("threshold exponent shifted", "e ** max(p)", "e ** (max(p) + 1)"),
    ("strict gauge boundary", "p) <= 1", "p) < 1"),
    ("wrong gauge scale", "F(1, t)", "F(t)"),
    ("doubling constant too small", "2 ** max(p)", "2 ** min(p)"),
    ("wrong doubling base", "2 ** max(p)", "3 ** max(p)"),
    ("empty cylinder omitted", 'return [""]', "return []"),
    ("left-branch cylinders only", 'for c in "01"', 'for c in "0"'),
    ("reverse lexical order", 'for c in "01"', 'for c in "10"'),
    ("outer shell missing", "range(depth + 1)", "range(depth)"),
    ("empty first word excluded", "range(level + 1)", "range(1, level + 1)"),
    ("axis pairs diagonalized", "out.extend((u, v)", "out.extend((u, u)"),
    ("swap pair order", "out.extend((u, v)", "out.extend((v, u)"),
    ("shift prefix bit", "(x >> i) & 1", "(x >> (i + 1)) & 1"),
    ("loosen prefix quantifier", "return all(", "return any("),
    ("lose second axis", "int(member(t, v))", "0"),
    ("lose first axis", "int(member(s, u))", "0"),
    ("change half-height", "member(t, v)), 2)", "member(t, v)), 3)"),
    ("code difference", "+ int(member(t, v))", "- int(member(t, v))"),
    ("eligibility off by one", "p >= len(ind) + 1", "p >= len(ind)"),
    ("strict eligibility", "p >= len(ind) + 1", "p > len(ind) + 1"),
    ("sparse count early", "len(ind) == count", "len(ind) + 1 == count"),
    ("off-support pollution", "arr = [F(0)]", "arr = [F(1)]"),
    ("wrong first slice", "arr[n] = code(s, t", "arr[n] = code(t, t"),
    ("wrong geometric index", "2 ** m)", "2 ** (m + 1))"),
    ("geometric base", "2 ** m)", "3 ** m)"),
    ("marker not fresh", "max(prior, len(w)) + 1", "max(1, prior, len(w))"),
    ("marker not least", "max(prior, len(w)) + 1", "max(prior, len(w)) + 2"),
    ("ignore word length", "max(prior, len(w)) + 1", "prior + 1"),
    ("drop prefix bits", "prefix | (1 <<", "0 | (1 <<"),
    ("move terminal bit", "1 << (last - 1)", "1 << last"),
    ("swap match axes", "out.append((s, t))", "out.append((t, s))"),
    ("repeat first axis", "s, a = extend(u, a)", "s, a = extend(u, 0)"),
    ("repeat second axis", "t, b = extend(v, b)", "t, b = extend(v, 0)"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] not in ([], ["--mutate"]):
        raise SystemExit("usage: verify_modular_regularity_independent.py [--mutate]")
    n, axis, gauge = run(KERNEL)
    print("PASS rectangles=%d ordered-one-axis=%d ordered-two-axis=%d" % (n, axis[0], axis[1]))
    print("PASS bounded-tests=%d/%d/%d distinct-matching=%d" % (*gauge, n))
    if sys.argv[1:]:
        for label, old, new in MUTATIONS:
            if KERNEL.count(old) != 1 or "\n" in old + new:
                raise SystemExit("ambiguous mutation: " + label)
            edited = KERNEL.replace(old, new)
            try:
                run(edited)
            except Rejected as why:
                print("REJECT %s: %s" % (label, why))
            else:
                raise SystemExit("surviving mutation: " + label)
        print("PASS %d/%d individual semantic mutations" % ((len(MUTATIONS),) * 2))


if __name__ == "__main__":
    main()
