import hashlib
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Refusal(Exception):
    pass


def need(ok, tag):
    if not ok:
        raise Refusal(tag)


def adj(n, edges):
    a = [[0] * n for _ in range(n)]
    for i, j in edges:
        need(0 <= i < n and 0 <= j < n and i != j and not a[i][j], "edge")
        a[i][j] = a[j][i] = 1
    return a


def moving(kind, n, d):
    p = n - (3 if kind == "F" else 2)
    sites = [1, d, p - 2] if kind == "F" else [1, d]
    edges = [(i, i + 1) for i in range(p - 1)]
    edges += [(i, p + j) for j, i in enumerate(sites)]
    return adj(n, edges)


def mm(a, b):
    cols = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def divide(x, y):
    z, rem = divmod(x, y)
    need(rem == 0, "divisibility")
    return z


def char(a):
    # Faddeev-LeVerrier; descending coefficients.
    n = len(a)
    b = [[int(i == j) for j in range(n)] for i in range(n)]
    c = [1]
    for j in range(1, n + 1):
        b = mm(a, b)
        z = divide(-tr(b), j)
        c.append(z)
        for i in range(n):
            b[i][i] += z
    return c


def poly(c, x):
    v = 0
    for a in c:
        v = v * x + a
    return v


def strip(c):
    while c and not c[0]:
        c.pop(0)
    return c


def sturm(c):
    n = len(c) - 1
    seq = [c, [(n - j) * c[j] for j in range(n)]]
    while seq[-1]:
        b = seq[-1]
        t = list(seq[-2])
        while len(t) >= len(b):
            v = Q(t[0], b[0])
            for i in range(len(b)):
                t[i] -= v * b[i]
            strip(t)
        z = math.lcm(*(Q(x).denominator for x in t))
        seq.append([-int(x * z) for x in t])
    return seq[:-1]


def variation(seq, x):
    v = [poly(p, x) for p in seq]
    v = [j for j in v if j]
    return sum((i < 0) != (j < 0) for i, j in zip(v, v[1:]))


def inertia_tree(a, x):
    # Congruence elimination of leaf pivots for xI-A. Test arguments
    # are nonintegral rationals, hence no integer matrix minor has x as root.
    n = len(a)
    parent = [-1] * n
    order = [0]
    for u in order:
        for v, av in enumerate(a[u]):
            if av and v != parent[u]:
                need(parent[v] == -1 and v != 0, "acyclic")
                parent[v] = u
                order.append(v)
    need(len(order) == n, "connected")
    piv = [x] * n
    for v in reversed(order[1:]):
        need(piv[v] != 0, "pivot")
        piv[parent[v]] -= Q(1, piv[v])
    return sum(y < 0 for y in piv)


def exterior(a, k):
    n = len(a)
    idx = list(itertools.combinations(range(n), k))
    ind = {x: i for i, x in enumerate(idx)}
    b = [[0] * len(idx) for _ in idx]
    for row, s in enumerate(idx):
        for v in s:
            for w, av in enumerate(a[v]):
                if av and w not in s:
                    sc = tuple(sorted((set(s) - {v}) | {w}))
                    count = sum(min(v, w) < z < max(v, w) for z in s)
                    b[row][ind[sc]] = (-1) ** count
    return b


def count_above(a, x):
    # Leading principal minors and Jacobi inertia, Bareiss integer updates.
    n = len(a)
    t = [[(x.numerator if i == j else 0) - x.denominator * v for j, v in enumerate(r)] for i, r in enumerate(a)]
    prev = 1
    neg = 0
    for j in range(n):
        p = t[j][j]
        need(p != 0, "rational nonsingular minor")
        neg += (p < 0) != (prev < 0)
        for i in range(j + 1, n):
            for h in range(i, n):
                v = divide(p * t[i][h] - t[i][j] * t[j][h], prev)
                t[i][h] = t[h][i] = v
        prev = p
    return neg


def eta_poly(q):
    return q ** 4 - 4 * q ** 2 - 1


def sign_bit(a, k):
    b = exterior(a, k)
    lo, hi = Q(2058, 1000), Q(2059, 1000)
    need(eta_poly(lo) < 0 < eta_poly(hi), "eta isolation")
    while True:
        v = count_above(b, lo + 2 * k - 2)
        w = count_above(b, hi + 2 * k - 2)
        if v == w:
            return (-1) ** v
        mid = (lo + hi) * Q(1, 2)
        if eta_poly(mid) > 0:
            hi = mid
        else:
            lo = mid


SCALE = 10000000
# Each row gives outward-rounded root cells, in decreasing order.
ROWS = (
    ("F", 48, 8, (20603414, 19978755), 0),
    ("F", 48, 9, (20595365, 19977470), 1),
    ("D", 48, 5, (20666749, 19935637), 0),
    ("D", 48, 6, (20635801, 19932345), 1),
    ("F", 80, 10, (20590264, 19993981), 0),
    ("F", 80, 11, (20587049, 19993789), 1),
    ("F", 80, 6, (20635801, 19994666, 19952178), 0),
    ("F", 80, 7, (20616045, 19994506, 19950780), 1),
    ("D", 80, 8, (20603414, 19978707), 0),
    ("D", 80, 9, (20595365, 19978075), 1),
    ("D", 80, 4, (20715806, 19980984, 19924197), 0),
    ("D", 80, 5, (20666749, 19980450, 19922128), 1),
    ("F", 120, 12, (20585033, 19997629), 0),
    ("F", 120, 13, (20583774, 19997581), 1),
    ("F", 120, 7, (20616045, 19997845, 19980629), 0),
    ("F", 120, 8, (20603414, 19997804, 19980265), 1),
    ("D", 120, 9, (20595365, 19991385), 0),
    ("D", 120, 10, (20590264, 19991223), 1),
    ("D", 120, 6, (20635801, 19991847, 19967435), 0),
    ("D", 120, 7, (20616045, 19991697, 19966845), 1),
)


def verify():
    a = adj(4, [(0, 1), (0, 2), (0, 3)])
    need(char(a) == [1, 0, -3, 0, 0], "claw polynomial")
    quo = [[0, 3], [1, 0]]
    need(char(quo) == [1, 0, -3] and tr(quo) == 0, "claw quotient")
    need(quo[0][0] * quo[1][1] - quo[0][1] * quo[1][0] == -3, "quotient determinant")
    need(sum(a[0][1:]) == quo[0][1] and all(row[0] == quo[1][0] for row in a[1:]), "equitable")
    sig = sturm(char(a))
    bounds = [Q(-2), Q(-17, 10), Q(-1, 10), Q(1, 10), Q(17, 10), Q(2)]
    vv = [variation(sig, x) for x in bounds]
    need([i - j for i, j in zip(vv, vv[1:])] == [1, 0, 1, 0, 1], "Sturm cells")
    ext = exterior(a, 2)
    need(char(ext) == [1, 0, -6, 0, 9, 0, 0], "signed compound")
    need(count_above(ext, Q(17, 10)) == 2 and count_above(ext, Q(7, 4)) == 0, "compound inertia")
    need(sign_bit(a, 2) == 1, "low sign")
    # K8 has seven pair sums equal to 6 and twenty-one equal to -2.
    a8 = adj(8, itertools.combinations(range(8), 2))
    need(sign_bit(a8, 2) == -1, "high sign parity")
    for x, j, target in [(Q(101, 50), 2, Q(165138101, 604974395601)),
                         (Q(2037, 1000), 3, Q(1233564136245601, 2129911263523245601))]:
        v = 0
        for _ in range(j):
            v = Q(1, x - v)
        w = x - Q(1, x) - v
        need(0 < w <= x * Q(1, 2) and w * (x - w) - 1 == target > 0, "end limits")
    need(eta_poly(Q(2057, 1000)) < 0 and Q(1, 2) + Q(2, 3) + Q(6, 7) > 2, "fixed bounds")
    rr = Q(4, 5)
    x = rr + Q(1, rr)
    for d in (3, 6, 12):
        for sign in (1, -1):
            v = Q(2, x) if sign == 1 else Q(0)
            for _ in range(d - 1):
                v = Q(1, x - v)
            h = sign * rr ** (2 * d)
            want = rr + (Q(1, rr) - rr) * h * Q(1, 1 + h)
            need(v == want, "signed reflection")
    eta_lo, eta_hi = Q(20581710, SCALE), Q(20581711, SCALE)
    need(eta_poly(eta_lo) < 0 < eta_poly(eta_hi), "fine eta cell")
    total = 0
    for kind, n, d, ticks, win in ROWS:
        a = moving(kind, n, d)
        k = len(ticks)
        for i, v in enumerate(ticks):
            low, high = Q(v, SCALE), Q(v + 1, SCALE)
            need(inertia_tree(a, low) == i + 1 and inertia_tree(a, high) == i, "indexed root cell")
            total += 1
        lo, hi = Q(sum(ticks), SCALE), Q(sum(ticks) + k, SCALE)
        need(lo > 2 * k, "lower endpoint")
        ok = hi < 2 * k - 2 + eta_lo if win else lo > 2 * k - 2 + eta_hi
        need(ok, "upper endpoint")
    fixed = [
        (33, [(2, 1), (29, 1)], (20366521, 20196628)),
        (33, [(2, 1), (30, 1)], (20208419, 20185438)),
        (32, [(1, 1), (29, 2)], (20581711, 19963745)),
        (33, [(2, 2)], (20581709, 19876576)),
        (34, [(2, 1)], (20197937, 19866369)),
    ]
    for p, sites, ticks in fixed:
        edges = [(i, i + 1) for i in range(p - 1)]
        last = p
        for i, length in sites:
            for _ in range(length):
                edges.append((i, last))
                i = last
                last += 1
        a = adj(35, edges)
        for i, v in enumerate(ticks):
            need(inertia_tree(a, Q(v, SCALE)) == i + 1, "fixed root left")
            need(inertia_tree(a, Q(v + 1, SCALE)) == i, "fixed root right")
            total += 1
        need(Q(sum(ticks), SCALE) >= 4 and Q(sum(ticks) + 2, SCALE) < 2 + eta_lo, "fixed range")
    print("PASS: exact adjacency, quotient, characteristic polynomials, Sturm, signed determinant.")
    summary = "PASS: two endpoint budgets, six reflection identities, %d indexed cells in %d trees."
    print(summary % (total, len(ROWS) + len(fixed)))


# mutation deck
MUTS = [
    ("[1, 0, -3, 0, 0]", "[1, 0, -4, 0, 0]"),
    ("quo = [[0, 3]", "quo = [[0, 2]"),
    ('== -3, "quotient determinant"', '== 3, "quotient determinant"'),
    ('== 0, "claw quotient"', '== 1, "claw quotient"'),
    ('== quo[0][1] and', '!= quo[0][1] and'),
    ("[1, 0, 1, 0, 1]", "[0, 0, 1, 0, 1]"),
    ("[1, 0, -6, 0, 9, 0, 0]", "[1, 0, -6, 0, 8, 0, 0]"),
    ("= (-1) ** count", "= 1 ** count"),
    ("== 2 and count_above", "== 1 and count_above"),
    ('== 1, "low sign"', '== -1, "low sign"'),
    ('== -1, "high sign parity"', '== 1, "high sign parity"'),
    ("165138101, 604974395601", "165138102, 604974395601"),
    ("1233564136245601, 2129911263523245601", "1233564136245600, 2129911263523245601"),
    ("Q(2057, 1000)", "Q(2059, 1000)"),
    ("Q(6, 7) > 2", "Q(5, 7) > 2"),
    ("Q(2, x) if sign", "Q(1, x) if sign"),
    ("range(d - 1)", "range(d - 2)"),
    ("rr ** (2 * d)", "rr ** (2 * d + 1)"),
    ("Q(20581710, SCALE)", "Q(20581712, SCALE)"),
    ("p - 2] if kind", "p - 3] if kind"),
    ('[1, d]\n    edges', '[2, d]\n    edges'),
    ("if kind == \"F\" else 2)", "if kind == \"F\" else 3)"),
    ("low, high = Q(v, SCALE), Q(v + 1, SCALE)", "low, high = Q(v, SCALE), Q(v, SCALE)"),
    ("i + 1 and inertia_tree", "i and inertia_tree"),
    ("Q(sum(ticks) + k, SCALE)", "Q(sum(ticks) + SCALE, SCALE)"),
    ("piv[parent[v]] -=", "piv[parent[v]] +="),
    ("sum(y < 0 for y in piv)", "sum(y > 0 for y in piv)"),
    ("q ** 4 - 4 * q ** 2 - 1", "q ** 4 - 4 * q ** 2 + 1"),
    ("neg += (p < 0) != (prev < 0)", "neg += (p < 0) == (prev < 0)"),
    ("seq.append([-int(x * z) for x in t])", "seq.append([int(x * z) for x in t])"),
    ("v = v * x + a", "v = v + x + a"),
    ("SCALE = 10000000", "SCALE = 10000001"),
    ("20603414, 19978755", "20603413, 19978755"),
    ("9, (20595365, 19977470), 1", "9, (20595365, 19977470), 0"),
    ("20366521, 20196628", "20366520, 20196628"),
    ("(30, 1)], (20208419", "(29, 1)], (20208419"),
]


def mutations():
    path = pathlib.Path(__file__).resolve()
    src = path.read_bytes().decode("ascii")
    a, tail = src.split("# mutation deck\n", 1)
    base = None
    with tempfile.TemporaryDirectory() as td:
        dest = pathlib.Path(td, "candidate.py")
        for index, pair in enumerate([None] + MUTS):
            if pair is None:
                changed = a
            else:
                old, new = pair
                need(a.count(old) == 1, "mutation anchor %d" % index)
                changed = a.replace(old, new)
            dest.write_bytes((changed + "# mutation deck\n" + tail).encode("ascii"))
            out = []
            for opt in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + opt + [str(dest)]
                run = subprocess.run(cmd, capture_output=True, timeout=60)
                need(not run.stderr, "child stderr %d" % index)
                if pair is None:
                    need(run.returncode == 0, "baseline")
                else:
                    rejected = run.returncode == 7 and run.stdout.startswith(b"REFUSED:")
                    need(rejected, "surviving mutation %d" % index)
                out.append(run.stdout)
            need(out[0] == out[1], "mode mismatch")
            if pair is None:
                base = hashlib.sha256(out[0]).hexdigest()
    print("PASS: %d physical source mutations refused in both modes; zero child stderr." % len(MUTS))
    print("Baseline stdout SHA-256: " + base)


def main():
    args = sys.argv[1:]
    if not args:
        verify()
    elif args == ["--mutations"]:
        mutations()
    elif len(args) == 5 and args[0] == "--bit" and args[1] in ("F", "D"):
        n, k, d = map(int, args[2:])
        need(2 <= k < n, "rank")
        print(sign_bit(moving(args[1], n, d), k))
    else:
        raise Refusal("usage: [--mutations | --bit F|D n k d]")


if __name__ == "__main__":
    try:
        main()
    except Refusal as exc:
        print("REFUSED: " + str(exc))
        sys.exit(7)
