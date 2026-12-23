# Independent determinant audit. Standard library, Python >= 3.9.
import ast
import inspect
import itertools
import math
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="strict", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", errors="strict", newline="\n")


class CheckError(Exception):
    pass


def check(ok, why):
    if not ok:
        raise CheckError(why)


# Production kernels. Bit positions refer to the given ordered edge list.
def terms(n, edges):
    lookup = {edge: 1 << j for j, edge in enumerate(edges)}
    out = Counter()
    for perm in itertools.permutations(range(n)):
        sign = 1
        moved = used = odd = 0
        for i, j in enumerate(perm):
            if i == j:
                continue
            bit = lookup.get((min(i, j), max(i, j)), 0)
            if not bit:
                break
            used |= bit
            odd ^= bit
            moved += 1
            if i > j:
                sign = -sign
        else:
            inversions = sum(1 for i, j in itertools.combinations(perm, 2) if i > j)
            out[moved, used, odd] += -sign if inversions % 2 else sign
    return {k: v for k, v in out.items() if v != 0}


def orders(n, edges):
    counts = Counter()
    for label in itertools.permutations(range(n)):
        bits = 0
        for i, (a, b) in enumerate(edges):
            if label[a] > label[b]:
                bits |= 1 << i
        counts[bits] += 1
    return counts


def direct(n, edges):
    expansion = terms(n, edges)
    hist = Counter()
    for bits, freq in orders(n, edges).items():
        coef = [0] * (n + 1)
        for (degree, used, odd), val in expansion.items():
            parity = bin(bits & odd).count("1") % 2
            coef[degree] += -val if parity else val
        check(not any(coef[1::2]), "odd determinant terms")
        hist[tuple(coef[::2])] += freq
    den = math.factorial(n)
    mean = tuple(F(sum(p[j] * f for p, f in hist.items()), den)
                 for j in range(n // 2 + 1))
    return hist, mean


def universe(n):
    edges = tuple(itertools.combinations(range(n), 2))
    labels = orders(n, edges)
    all_terms = terms(n, edges)
    size = 1 << len(edges)
    rows = [[0] * (n // 2 + 1) for mask in range(size)]
    sums = {}
    for (degree, used, odd), val in all_terms.items():
        check(degree % 2 == 0, "odd contribution")
        if odd not in sums:
            sums[odd] = sum(-f if bin(mask & odd).count("1") % 2 else f
                            for mask, f in labels.items())
        rows[used][degree // 2] += val * sums[odd]
    for j in range(len(edges)):
        bit = 1 << j
        for mask in range(size):
            if mask & bit:
                left, right = rows[mask], rows[mask ^ bit]
                for k in range(len(left)):
                    left[k] += right[k]
    return rows


def lowroots(row):
    c = list(row)
    if not c or c[0] <= 0 or min(c) < 0:
        return False
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    if len(c) <= 2:
        return True
    if len(c) == 3:
        a, b, d = c
        return b*b - 4*a*d >= 0
    check(len(c) == 4, "unhandled degree")
    a, b, d, e = c
    disc = b*b*d*d - 4*a*d*d*d - 4*b*b*b*e - 27*a*a*e*e + 18*a*b*d*e
    return disc >= 0


def eval_signed(row, x):
    acc = 0
    for j, val in enumerate(row):
        signed = -val if j % 2 else val
        acc = acc*x + signed
    return acc


def jets(top):
    # D^r tanh(0), from y'=1-y*y by integer Leibniz.
    t = [0, 1]
    for r in range(1, 2*top-1):
        t.append(-sum(math.comb(r, j)*t[j]*t[r-j] for j in range(r+1)))
    return t


def bern(top):
    b = [F(1)]
    for k in range(1, 2*top+1):
        b.append(F(-sum(math.comb(k+1, j)*b[j] for j in range(k)), k+1))
    return b


def perturb(h):
    # Upper/lower bounds on cubic evaluated at the four endpoints.
    q = F(34, 15)
    x1 = 6 - 3*h*h
    x2 = 9 - 6*h*h
    mid = q + h**6
    # sqrt(q) in (1,2); direction is essential.
    lo3, hi3 = mid + 2*h**3, mid + 4*h**3
    bounds = []
    for x in (0, 1, 3, 4):
        base = ((x-x1)*x+x2)*x
        bounds.append((base-hi3, base-lo3))
    return (x1, x2, lo3, hi3), bounds


# Explicit input fixtures, not graph construction algorithms.
GRAPHS = (
    ("C4", 4, ("01","12","23","03")),
    ("C6", 6, ("01","12","23","34","45","05")),
    ("K4", 4, ("01","02","03","12","13","23")),
    ("diamond/chord", 4, ("01","02","03","12","23")),
    ("K2,3", 5, ("02","03","04","12","13","14")),
    ("K5", 5, ("01","02","03","04","12","13","14","23","24","34")),
    ("K3,3", 6, ("03","04","05","13","14","15","23","24","25")),
    ("wheel:rim4", 5, ("01","12","23","03","04","14","24","34")),
    ("C4+leaf", 5, ("01","12","23","03","04")),
    ("Q3", 8, ("01","02","04","13","15","23","26","37","45","46","57","67")),
)
TARGETS = (
    (1,4,F(4,3)), (1,6,9,F(34,15)), (1,6,1), (1,5,F(4,3)),
    (1,6,4), (1,10,5), (1,9,12,F(8,5)), (1,8,F(20,3)),
    (1,5,F(10,3)), (1,12,38,F(484,15),F(171,35)),
)


# Validation layer and mutation driver.
def test_kernel(name, fn):
    triangle = ((0, 1), (0, 2), (1, 2))
    square = ((0, 1), (0, 3), (1, 2), (2, 3))
    if name == "terms":
        pairs = {(0, 0, 0): 1, (2, 1, 0): 1, (2, 2, 0): 1, (2, 4, 0): 1}
        check(fn(3, triangle) == pairs, "three transpositions and odd cancellation")
        check(fn(4, square)[4, 15, 15] == 2, "oriented square sign")
    elif name == "orders":
        check(fn(3, triangle) == {0:1, 1:1, 3:1, 4:1, 6:1, 7:1}, "six transitive orders")
        check(fn(4, ((0, 2),)) == {0:12, 1:12}, "isolated label multiplicities")
    elif name == "direct":
        h, m = fn(4, square)
        check(h == {(1, 4, 0):16, (1, 4, 4):8} and m == (1, 4, F(4, 3)), "signed raw average")
    elif name == "universe":
        r = fn(4)
        check(len(r) == 64 and r[0] == [24, 0, 0] and r[-1] == [24, 144, 24],
              "complete/empty subset sums")
        check(r[45] == [24, 96, 32], "square subset transform")
    elif name == "lowroots":
        for c, truth in [([1, 2, 1], True), ([1, 1, 1], False), ([1, 3, 3, 1], True),
                         ([1, 1, 1, 1], False), ([1, 0, 0], True), ([1, -1], False)]:
            check(fn(c) == truth, "discriminant/positivity")
    elif name == "eval_signed":
        check(fn((1, 3, 2), 4) == 6 and fn((1, 4), 2) == -2, "Horner substitutions")
    elif name == "jets":
        check(fn(4) == [0,1,0,-2,0,16,0,-272], "derivatives through seven")
    elif name == "bern":
        check(fn(3) == [1,F(-1,2),F(1,6),0,F(-1,30),0,F(1,42)], "Bernoulli recurrence")
    elif name == "perturb":
        par, bound = fn(F(1, 2))
        check(par == (F(21,4), F(15,2), F(34,15)+F(1,64)+F(1,4),
                      F(34,15)+F(1,64)+F(1,2)), "perturbation Vieta")
        check(bound[1] == (F(13,4)-par[3], F(13,4)-par[2]), "endpoint direction")
    else:
        raise CheckError("missing independent test")


# Each edit is local to one production function, at a different unique anchor.
# No success by crash, timeout, SyntaxError, global override, or output difference.
EDITS = {
    "terms":[("odd ^= bit", "odd |= bit"), ("if inversions % 2 else sign", "if inversions % 2 else -sign")],
    "orders":[("bits |= 1 << i", "bits |= 2 << i"), ("counts[bits] += 1", "counts[bits] += 2")],
    "direct":[("coef[degree] += -val if parity else val", "coef[degree] += val if parity else val"),
              ("den = math.factorial(n)", "den = math.factorial(n+1)")],
    "universe":[("rows[used][degree // 2] += val * sums[odd]", "rows[used][degree // 2] -= val * sums[odd]"),
                ("left[k] += right[k]", "left[k] -= right[k]")],
    "lowroots":[("4*a*d >= 0", "4*a*d > 0"), ("return disc >= 0", "return disc > 0")],
    "eval_signed":[("signed = -val if j % 2 else val", "signed = val if j % 2 else val"),
                   ("acc = acc*x + signed", "acc = acc + signed")],
    "jets":[("range(1, 2*top-1)", "range(1, 2*top-2)"), ("t.append(-sum(", "t.append(sum(")],
    "bern":[("math.comb(k+1, j)", "math.comb(k, j)"), ("range(k)), k+1)", "range(k)), k+2)")],
    "perturb":[("x2 = 9 - 6*h*h", "x2 = 9 - 3*h*h"), ("mid + 4*h**3", "mid + 3*h**3")],
}


def audit():
    text = Path(__file__).read_bytes()
    check(b"\r" not in text and text.decode("utf-8").endswith("\n"), "source encoding")
    tree = ast.parse(text)
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Assert, ast.Div)), "forbidden arithmetic")
        check(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            check(isinstance(node.right, ast.Constant) and type(node.right.value) is int
                  and node.right.value >= 0, "power exponent")
    kernels = [fn for fn in tree.body if isinstance(fn, ast.FunctionDef)
               and fn.lineno > terms.__code__.co_firstlineno-1 and fn.lineno < test_kernel.__code__.co_firstlineno]
    check({fn.name for fn in kernels} == set(EDITS), "kernel coverage")
    killed = 0
    for name, edits in EDITS.items():
        orig = globals()[name]
        test_kernel(name, orig)
        source = inspect.getsource(orig)
        check(len({a for a, b in edits}) >= 2, "anchor diversity")
        for anchor, changed in edits:
            check(source.count(anchor) == 1 and anchor != changed, "unique mutation")
            private = dict(globals())
            exec(compile(source.replace(anchor, changed), "<mutation>", "exec"), private)
            try:
                test_kernel(name, private[name])
            except CheckError:
                killed += 1
            else:
                raise CheckError("survived: "+name+" "+anchor)
    print("production=%d mutants=%d" % (len(kernels), killed))


def run():
    audit()
    for (name, n, edge_strings), target in zip(GRAPHS, TARGETS):
        edges = tuple(tuple(map(int, e)) for e in edge_strings)
        hist, mean = direct(n, tuple(sorted(edges)))
        check(sum(hist.values()) == math.factorial(n), "complete labellings")
        check(mean[:2] == (1, len(edges)) and mean == target, "all exact coefficients")
        print(name, sum(hist.values()), " ".join(map(str, mean)))
        if name in ("C4", "C6"):
            print("  frequencies", sorted(hist.items()))
            # Deliberately different oracle: do not group labellings. Compute
            # det at s=1,w1=0,1,2,3 by the literal row-permutation formula.
            word = tuple(range(n))
            perm_terms = []
            for perm in itertools.permutations(word):
                if all(i == j or (min(i,j),max(i,j)) in edges for i,j in enumerate(perm)):
                    inv = sum(a>b for a,b in itertools.combinations(perm,2))
                    perm_terms.append((perm, -1 if inv%2 else 1))
            raw = Counter()
            for label in itertools.permutations(word):
                sums = [0]*(n//2+1)
                desc = sum(label[j] > label[(j+1)%n] for j in word)
                for perm, perm_sign in perm_terms:
                    value = perm_sign
                    fixed = 0
                    for i,j in enumerate(perm):
                        if i == j:
                            fixed += 1
                        elif label[i] > label[j]:
                            value = -value
                    for x in range(n//2+1):
                        sums[x] += value * pow(x, fixed)
                constant = 4 if desc%2 else 0
                check(sums[0] == constant, "per-labelling proposition sign")
                raw[tuple(sums)] += 1
            # Distinct x^2 points determine the full cycle polynomial.
            witness = Counter()
            for c,count in hist.items():
                vals = tuple(sum(a*pow(x,n-2*j) for j,a in enumerate(c))
                             for x in range(n//2+1))
                witness[vals] += count
            check(raw == witness, "ungrouped independent determinant average")
            expansion = terms(n, tuple(sorted(edges)))
            for bits in range(1 << n):
                # Relative to the forward cycle, exactly the closing edge
                # changes sign when all upper-triangle entries are positive.
                product = 1 if bin(bits).count("1")%2 else -1
                determinant = sum(-v if bin(bits & odd).count("1")%2 else v
                                  for (k,used,odd),v in expansion.items() if k==n)
                check(determinant == 2-2*product, "all signed constant terms")
            expected = {(1,6,9,0):312, (1,6,9,4):408}
            if n == 6:
                check(hist == expected, "six-cycle constant histogram")
        if n <= 6:
            check(lowroots(mean), "small graph roots")
        else:
            signs = [eval_signed(mean, F(x, 20)) for x in range(301)]
            indices = [i for i in range(1, len(signs)) if signs[i]*signs[i-1] < 0]
            check(len(indices) == 4, "quartic positive brackets")
            print("  quartic brackets (numerators over 20)", [(i-1, i) for i in indices])
    for n in range(1, 7):
        rows = universe(n)
        check(all(lowroots(p) and p[0] == math.factorial(n) for p in rows), "exhaustive roots")
        print("all labelled graphs", n, len(rows))
    b, t = bern(80), jets(80)
    for m in range(1, 81):
        f = math.factorial(2*m-1)
        tan = F(2*t[2*m-1], f)
        check(t[2*m-1] % 3 == 1, "odd tangent jet unit")
        check(b[2*m].denominator % 3 == 0 and b[2*m].denominator % 9 != 0, "single factor 3")
        check(tan == F((2 << (2*m))*((1 << (2*m))-1)*b[2*m], f*2*m), "Bernoulli identity")
        check((2+tan).denominator % 3 == 0 or m == 1, "nonintegral target")
    p, bounds = perturb(F(1, 20))
    check(bounds[0][1] < 0 < bounds[1][0] and bounds[2][1] < 0 < bounds[3][0], "positive roots")
    print("C6 h=1/20 endpoint signs - + - +; odd jets/Bernoulli through m=80")


if __name__ == "__main__":
    run()
