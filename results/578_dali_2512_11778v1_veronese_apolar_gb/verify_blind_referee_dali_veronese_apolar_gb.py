"""Exact, offline, homogeneous initial ideals for a cubic in six variables."""
import ast
import hashlib
import itertools
import math
import pathlib
import random
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as Q

R = tuple(range(6))
T = tuple(itertools.combinations(R, 3))
P = tuple(itertools.combinations_with_replacement(range(3), 2))
Z = (0,) * 6
E = tuple(tuple(int(i == j) for j in R) for i in R)
ALL = ((1, 0, 0), (1, -1, 0), (1, 0, -1), (0, 1, 0), (0, 1, -1), (0, 0, 1))
SIG = (1, -1, -1, 1, -1, 1)
for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Discrepancy(Exception):
    pass


def check(value, name):
    if not value:
        raise Discrepancy(name)


def hx(data):
    return hashlib.sha256(data).hexdigest()


def exp(ids):
    return tuple(ids.count(i) for i in R)


MON = [tuple(exp(ids) for ids in itertools.combinations_with_replacement(R, k)) for k in range(5)]


def lab(a):
    return "".join(str(i + 1) * n for i, n in enumerate(a)) or "1."


def key(a, o):
    return tuple(-a[i] for i in o)


def add(g, f, c):
    for a, b in f.items():
        v = g.get(a, 0) + c * b
        if v:
            g[a] = v
        else:
            g.pop(a, None)


def product(f, g):
    out = {}
    for a, v in f.items():
        for b, w in g.items():
            t = tuple(x + y for x, y in zip(a, b))
            add(out, {t: v * w}, 1)
    return out


def perm_sign(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1:])


def det3(a, b, c):
    return sum(perm_sign(p) * a[p[0]] * b[p[1]] * c[p[2]] for p in itertools.permutations(range(3)))


def sq(u):
    return tuple(u[i] * u[j] for i, j in P)


def det6(rows):
    # Bareiss elimination, including row interchanges.
    a = [list(r) for r in rows]
    s = d = 1
    for k in range(5):
        h = next((i for i in range(k, 6) if a[i][k]), None)
        if h is None:
            return 0
        if h != k:
            a[h], a[k] = a[k], a[h]
            s = -s
        p = a[k][k]
        for i in range(k + 1, 6):
            for j in range(k + 1, 6):
                n = a[i][j] * p - a[i][k] * a[k][j]
                check(n % d == 0, "bareiss")
                a[i][j] = n // d
        d = p
    return s * a[5][5]


def columns(pts, signs):
    return [tuple(c * x for x in sq(u)) for u, c in zip(pts, signs)]


def determinant(cols):
    l = [{E[i]: col[j] for i, col in enumerate(cols) if col[j]} for j in R]
    ans = {}
    for p in itertools.permutations(range(3)):
        f = {Z: 1}
        for i, j in enumerate(p):
            f = product(f, l[P.index(tuple(sorted((i, j))))])
        add(ans, f, perm_sign(p))
    return ans


def cb(pts, signs):
    out = {}
    for i, j, k in T:
        t = det3(pts[i], pts[j], pts[k])
        val = signs[i] * signs[j] * signs[k] * t * t
        if val:
            out[exp((i, j, k))] = val
    return out


def deriv(f, a, mode):
    out = {}
    for b, c in f.items():
        w = tuple(x - y for x, y in zip(b, a))
        if min(w) < 0:
            continue
        if mode == "D":
            for x, y in zip(b, w):
                c *= math.factorial(x) // math.factorial(y)
        out[w] = c
    return out


def scan(mons, images):
    """Column echelon with backward certificates; monic kernel relations have earlier tails."""
    basis, std, ker = {}, [], {}
    for a in mons:
        r = dict(images[a])
        h = {a: 1}
        while r:
            p = min(r)
            v = r[p]
            if p not in basis:
                scale = Q(1, v)
                basis[p] = ({b: k * scale for b, k in r.items()}, {b: k * scale for b, k in h.items()})
                std.append(a)
                break
            s, t = basis[p]
            add(r, s, -v)
            add(h, t, -v)
        else:
            ker[a] = h
    return std, ker


def apply(h, images):
    tot = {}
    for a, v in h.items():
        add(tot, images[a], v)
    return tot


def divides(a, b):
    return all(i <= j for i, j in zip(a, b))


def packed(poly):
    return ",".join(lab(a) + ":" + str(poly[a]) for a in sorted(poly))


def lines(pts):
    return frozenset(t for t in T if det3(*(pts[k] for k in t)) == 0)


def frames(ls):
    return [f for f in itertools.combinations(R, 4) if not any(set(t) <= set(f) for t in ls)]


def system_census():
    families = set()

    def grow(i, ls):
        families.add(frozenset(ls))
        for j in range(i, len(T)):
            t = T[j]
            if all(len(set(t) & set(u)) == 1 for u in ls):
                grow(j + 1, ls + [t])

    grow(0, [])
    counts = Counter(map(len, families))
    check(counts == {0: 1, 1: 20, 2: 90, 3: 120, 4: 30}, "incidence-count")
    check(all(frames(ls) for ls in families), "frame")
    # Construct representatives by a separate grid search, not by combinatorial assumption.
    pts = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1))
    grid = sorted(set(itertools.product(range(-2, 4), range(-2, 4), (1,))) - set(pts))
    reps = {}
    for a, b in itertools.combinations(grid, 2):
        cand = pts + (a, b)
        if det6(list(map(sq, cand))):
            ls = lines(cand)
            reps.setdefault(len(ls), ls)
            if len(reps) == 5:
                break
    realized = set()
    for ls in reps.values():
        for p in itertools.permutations(R):
            realized.add(frozenset(tuple(sorted(p[i] for i in t)) for t in ls))
    check(realized == families, "realizability")
    return sorted(counts.items()), sorted(Counter(len(frames(ls)) for ls in families).items())


def gram(pts, signs, i, j):
    u, v = pts[i], pts[j]
    n = tuple(u[(r+1) % 3] * v[(r+2) % 3] - u[(r+2) % 3] * v[(r+1) % 3] for r in range(3))
    out = {}
    for k in R:
        val = sum(a*b for a, b in zip(n, pts[k])) ** 2 * signs[i] * signs[j] * signs[k]
        if val:
            out[E[k]] = val
    return out


def initial(h, mode, o, fr):
    images = {a: deriv(h, a, mode) for row in MON for a in row}
    minimal, degrees, qker, tail = [], [], {}, []
    for d in range(5):
        mons = sorted(MON[d], key=lambda a: key(a, o))
        std, ker = scan(mons, images)
        check(len(std) == (1, 6, 6, 1, 0)[d], "hilbert")
        for a, g in ker.items():
            check(not apply(g, images) and g[a] == 1 and max(g, key=lambda b: key(b, o)) == a, "certificate")
        new = [a for a in ker if not any(divides(b, a) for b in minimal)]
        if d == 2:
            qker = ker
        if d == 3:
            tail = [x for x in mons if not any(divides(b, x) for b in minimal)]
            if fr:
                wanted = [exp((o[0], o[1], o[j])) for j in (2, 3)]
                check(all(z in tail for z in wanted) and bool(new), "triangle")
            check(set(tail) == set(new) | set(std), "shadow")
        minimal.extend(new)
        degrees.append(tuple(map(lab, new)))
    check(all(any(divides(g, a) for g in minimal) for a in MON[4]), "closure")
    # The original ideal really is generated by its 15 quadrics: span their linear multiples in degree 3.
    lifted = {i: product(g, {b: 1}) for i, (g, b) in enumerate(itertools.product(qker.values(), E))}
    keep, _ = scan(list(lifted), lifted)
    check(len(keep) == 55, "quadric multiples")
    quart = {i: product(lifted[k], {b: 1}) for i, (k, b) in enumerate(itertools.product(keep, E))}
    check(len(scan(list(quart), quart)[0]) == 126, "quartic multiples")
    return tuple(degrees), tuple(map(lab, tail)), tuple(packed(g) for g in qker.values())


def general(rng):
    while True:
        pts = tuple(tuple(rng.randrange(-5, 6) for _ in range(3)) for _ in R)
        if det6(list(map(sq, pts))) and not lines(pts):
            return pts


def checks():
    check([len(q) for q in MON] == [1, 6, 21, 56, 126], "monomials")
    check(det3((1, 2, 3), (-2, 3, 5), (4, -3, -7)) == -12, "orientation")
    check(exp((0, 0, 4)) == (2, 0, 0, 0, 1, 0), "exponents")
    order = "11 12 13 14 15 16 22 23 24 25 26 33 34 35 36 44 45 46 55 56 66"
    check(" ".join(lab(a) for a in sorted(MON[2], key=lambda a: key(a, R))) == order, "grevlex")
    gcols = [(1, 0, 0, 0, 0, 0), (-1, 1, 0, -1, 0, 0), (-1, 0, 1, 0, 0, -1),
             (0, 0, 0, 1, 0, 0), (0, 0, 0, -1, 1, -1), (0, 0, 0, 0, 0, 1)]
    check(columns(ALL, SIG) == gcols and det6(gcols) == 1, "gprime")
    check(det6(columns(ALL, (1,) * 6)) == -1, "unimodular")
    check({lab(exp(t)) for t in lines(ALL)} == {"124", "136", "456", "235"}, "missing")
    anti = [[(i + 1) * int(i + j == 5) for j in R] for i in R]
    check(det6(anti) == -720, "signed determinant")
    f = determinant(E)
    check(len(f) == 5 and f[exp((1, 2, 4))] == 2, "original")
    for mode, v in (("C", -1), ("D", -2)):
        check(deriv(f, exp((1, 1)), mode) == {E[5]: v}, "nonsquare")
        check(deriv({exp((0, 0, 0)): 1}, E[0], mode) == {exp((0, 0)): (3 if mode == "D" else 1)}, "cube")
    k2 = {exp((1, 1)): 1, exp((0, 3)): 1}
    z2 = {a: deriv(f, a, "C") for a in k2}
    check(not apply(k2, z2) and apply(k2, {a: deriv(f, a, "D") for a in k2}) == {E[5]: -1}, "ideals")
    # Shear x^3 -> (x+y)^3: dx-dy is differential, not a contraction annihilator.
    h = {exp((0,) * (3-k) + (1,) * k): math.comb(3, k) for k in range(4)}
    for mode in ("D", "C"):
        lhs = deriv(h, E[0], mode)
        add(lhs, deriv(h, E[1], mode), -1)
        check(bool(lhs) == (mode == "C"), "shear")
    print("incidences; frames", system_census())
    rng = random.Random(516)
    cases = [("plus", ALL, (1,) * 6), ("gprime", ALL, SIG)]
    for j in range(3):
        cases.append(("general" + str(j + 1), general(rng), (1, -2, 3, -1, 2, 1)))
    for name, pts, c in cases:
        h = determinant(columns(pts, c))
        check(h == cb(pts, c) and all(max(a) == 1 for a in h), "cauchy-binet")
        for i in R:
            for j in R:
                check(deriv(h, exp((i, j)), "D") == gram(pts, c, i, j), "trace")
            maps = {j: deriv(h, exp((i, j)), "D") for j in R}
            check(len(scan(R, maps)[0]) == 3 and [j for j in R if not maps[j]] == [i], "colon")
        fs = frames(lines(pts))
        f = fs[0]
        o = f + tuple(i for i in R if i not in f)
        orders = list(dict.fromkeys((o, tuple(reversed(o)), R, (4, 1, 5, 2, 3, 0))))
        print(name, "points", pts, "support", len(h), "orders", len(orders))
        for order in orders:
            fr = tuple(sorted(order[:4])) in fs
            d = initial(h, "D", order, fr)
            check(d == initial(h, "C", order, fr), "actions")
            deg, tails, quads = d
            print(" order", "".join(str(i + 1) for i in order), "min2,3,4", deg[2:], "q-only3", tails)
            print(" quadrics", hx("|".join(quads).encode("ascii")))
            if order == orders[0]:
                print(" basis", " ; ".join(quads))
    print("verified")


def flags():
    return tuple(map(int, (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)))


def mutations():
    # Complete lines are changed only in the implementation preceding this function.
    changes = [
        ("tuple(ids.count(i) for i in R)", "tuple(int(i in ids) for i in R)"),
        ("tuple(-a[i] for i in o)", "tuple(a[i] for i in o)"),
        (" + c * b", " - c * b"),
        ("tuple(x + y for x, y in zip(a, b))", "tuple(max(x, y) for x, y in zip(a, b))"),
        ("{t: v * w}", "{t: v + w}"),
        ("(-1) ** sum(x > y", "(-1) ** sum(x < y"),
        ("b[p[1]] * c[p[2]]", "b[p[2]] * c[p[1]]"),
        ("tuple(u[i] * u[j] for i, j in P)", "tuple(u[i] + u[j] for i, j in P)"),
        ("return s * a[5][5]", "return -s * a[5][5]"),
        ("s = -s", "s = s"),
        ("tuple(c * x for x in sq(u))", "tuple(x for x in sq(u))"),
        ("add(ans, f, perm_sign(p))", "add(ans, f, 1)"),
        ("signs[k] * t * t", "signs[k] * t"),
        ("tuple(x - y for x, y in zip(b, a))", "tuple(y - x for x, y in zip(b, a))"),
        ("if min(w) < 0:", "if min(w) <= 0:"),
        ("math.factorial(x) // math.factorial(y)", "math.factorial(x - y)"),
        ("if mode == \"D\":", "if mode == \"C\":"),
        ("add(h, t, -v)", "add(h, t, v)"),
        ("{a: 1}", "{a: -1}"),
        ("all(i <= j for i, j in zip(a, b))", "all(i < j for i, j in zip(a, b))"),
        ("== 1 for u in ls", "<= 1 for u in ls"),
        ("grow(j + 1, ls + [t])", "grow(j + 2, ls + [t])"),
        ("if not any(set(t) <= set(f) for t in ls)", "if any(set(t) <= set(f) for t in ls)"),
        ("== 0)", "!= 0)"),
        ("u[(r+2) % 3] * v[(r+1) % 3]", "u[(r+1) % 3] * v[(r+2) % 3]"),
        ("zip(n, pts[k])) ** 2", "zip(n, pts[k])) ** 1"),
        ("grow(0, [])", "grow(1, [])"),
        ("        d = p", "        d = 1"),
        ("for k in range(5):", "for k in range(4):"),
        ("tuple(sorted((i, j)))", "tuple(sorted((j, j)))"),
    ]
    own = pathlib.Path(__file__).read_bytes()
    left, right = own.decode("ascii").split("def mutations():", 1)
    b, s, o = flags()
    check((b, s) == (1, 1) and o in (0, 1), "parent flags")
    cmd = [sys.executable, "-B", "-S"] + ["-O"] * o
    with tempfile.TemporaryDirectory() as tmp:
        fname = pathlib.Path(tmp, "mutant.py")
        for i, (src, dst) in enumerate(changes, 1):
            rows = left.splitlines(True)
            places = [n for n, line in enumerate(rows) if src in line]
            check(len(places) == 1, "mutation location " + str(i))
            n = places[0]
            rows[n] = rows[n].replace(src, dst)
            blob = ("".join(rows) + "def mutations():" + right).encode("ascii")
            fname.write_bytes(blob)
            check(sum(a != z for a, z in zip(own.splitlines(), blob.splitlines())) == 1, "line change")
            proc = subprocess.run(cmd + [str(fname), "--child", str(o)], stdout=subprocess.PIPE,
                                  stderr=subprocess.PIPE, timeout=120, check=False)
            out = proc.stdout.decode("ascii").splitlines()
            token = "child flags 1 1 " + str(o)
            check(proc.returncode == 73 and not proc.stderr and out[0] == token and out[-1].startswith("KILL "),
                  "survived or invalid child " + str(i) + ": " + repr((proc.returncode, proc.stderr, out[-2:])))
            print("mutant", i, hx(blob), out[-1])
    print("physical kills", len(changes), "child flags verified")


def main():
    src = pathlib.Path(__file__).read_bytes()
    check(all(c < 128 for c in src) and b"\r" not in src and src.endswith(b"\n"), "format")
    check(max(map(len, src.splitlines())) <= 115, "width")
    tree = ast.parse(src)
    check(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "syntax gates")
    check(sys.version_info[:2] >= (3, 9), "runtime")
    child = sys.argv[1:2] == ["--child"]
    if child:
        f = flags()
        if f != (1, 1, int(sys.argv[2])):
            return 72
        print("child flags", *f)
    else:
        print("runtime verified; dual-mode flags checked")
    try:
        checks()
    except Discrepancy as ex:
        print("KILL", str(ex))
        return 73
    if sys.argv[1:] == ["--mutate"]:
        mutations()
    return 0


if __name__ == "__main__":
    sys.exit(main())
