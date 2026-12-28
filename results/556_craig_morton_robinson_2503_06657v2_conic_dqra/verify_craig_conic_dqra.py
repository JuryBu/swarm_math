import itertools
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def must(ok, label):
    if not ok:
        raise Bad(label)


def fuse(i, j):
    if abs(i) != abs(j):
        return i if abs(i) > abs(j) else j
    return min(i, j)


# A finite table independent of the peeling construction: one physical line per cell.
TABLE = (
    (-3, -3, -3),  # finite cell
    (-3, -2, -3),  # finite cell
    (-3, -1, -3),  # finite cell
    (-3, 0, -3),  # finite cell
    (-3, 1, -3),  # finite cell
    (-3, 2, -3),  # finite cell
    (-3, 3, -3),  # finite cell
    (-2, -3, -3),  # finite cell
    (-2, -2, -2),  # finite cell
    (-2, -1, -2),  # finite cell
    (-2, 0, -2),  # finite cell
    (-2, 1, -2),  # finite cell
    (-2, 2, -2),  # finite cell
    (-2, 3, 3),  # finite cell
    (-1, -3, -3),  # finite cell
    (-1, -2, -2),  # finite cell
    (-1, -1, -1),  # finite cell
    (-1, 0, -1),  # finite cell
    (-1, 1, -1),  # finite cell
    (-1, 2, 2),  # finite cell
    (-1, 3, 3),  # finite cell
    (0, -3, -3),  # finite cell
    (0, -2, -2),  # finite cell
    (0, -1, -1),  # finite cell
    (0, 0, 0),  # finite cell
    (0, 1, 1),  # finite cell
    (0, 2, 2),  # finite cell
    (0, 3, 3),  # finite cell
    (1, -3, -3),  # finite cell
    (1, -2, -2),  # finite cell
    (1, -1, -1),  # finite cell
    (1, 0, 1),  # finite cell
    (1, 1, 1),  # finite cell
    (1, 2, 2),  # finite cell
    (1, 3, 3),  # finite cell
    (2, -3, -3),  # finite cell
    (2, -2, -2),  # finite cell
    (2, -1, 2),  # finite cell
    (2, 0, 2),  # finite cell
    (2, 1, 2),  # finite cell
    (2, 2, 2),  # finite cell
    (2, 3, 3),  # finite cell
    (3, -3, -3),  # finite cell
    (3, -2, 3),  # finite cell
    (3, -1, 3),  # finite cell
    (3, 0, 3),  # finite cell
    (3, 1, 3),  # finite cell
    (3, 2, 3),  # finite cell
    (3, 3, 3),  # finite cell
)


def chain(k, literal=False):
    elems = tuple(range(-k, k + 1))
    data = {(i, j): v for i, j, v in TABLE}
    mul = (lambda i, j: data[i, j]) if literal else fuse
    return elems, 0, min, max, mul, lambda a: -a, lambda a: -a, lambda a: -a


def diamond():
    elems = (0, 1, 2, 3)
    data = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 0, 2), (0, 3, 2, 3))
    opp = (3, 1, 2, 0).__getitem__
    return elems, 1, int.__and__, int.__or__, lambda a, b: data[a][b], opp, opp, opp


def tr(n, sign):
    return (n, n + 1, sign)


E = tr(0, 0)


def val(f, n):
    return f[n % 2] + 2 * (n // 2)


def trans(f):
    return f[1] == f[0] + 1


def order(f, g):
    if f[:2] == g[:2]:
        return f[2] <= g[2]
    return f[0] <= g[0] and f[1] <= g[1]


@lru_cache(None)
def mult(f, g):
    a, b = val(f, g[0]), val(f, g[1])
    tag = fuse(f[2], g[2]) if trans(f) and trans(g) else 0
    return a, b, tag


@lru_cache(None)
def meet(f, g):
    if order(f, g):
        return f
    if order(g, f):
        return g
    return tr(min(f[0], g[0]), 1)


@lru_cache(None)
def join(f, g):
    if order(f, g):
        return g
    if order(g, f):
        return f
    return tr(max(f[0], g[0]), -1)


@lru_cache(None)
def right(f):
    def coord(j):
        return max(2 * ((j - f[i]) // 2) + i for i in (0, 1))
    return coord(0), coord(1), -f[2]


@lru_cache(None)
def left(f):
    def coord(j):
        return min(2 * ((j - f[i] + 1) // 2) + i for i in (0, 1))
    return coord(0), coord(1), -f[2]


@lru_cache(None)
def reflect(f):
    return -val(f, 0), -val(f, -1), -f[2]


def window(k):
    elems = [E]
    for t in range(-k, k + 1):
        elems.extend((tr(t, -1), tr(t, 1), (t, t, 0), (t - 1, t + 1, 0)))
    return tuple(elems), E, meet, join, mult, right, left, reflect


def check(model, conic, reversed_sum=True):
    xs, e, inf, sup, mul, r, l, neg = model

    def le(a, b):
        return inf(a, b) == a

    def div(c, b):
        return l(mul(b, r(c)))

    def back(a, c):
        return r(mul(l(c), a))

    must(r(e) == e == l(e) == neg(e), "odd")
    for a in xs:
        must(mul(e, a) == mul(a, e) == a, "unit")
        must(r(l(a)) == a == l(r(a)) and neg(neg(a)) == a, "involutions")
        must(neg(r(a)) == l(neg(a)), "Di")
        must(back(a, e) == r(a) and div(e, a) == l(a), "linear definitions")
        if conic:
            must(le(a, e) or le(e, a), "conicity")
        if a != e:
            must(e not in (r(a), l(a), neg(a)), "unary irreducibility")
        for b in xs:
            m, j = inf(a, b), sup(a, b)
            must(le(m, a) and le(m, b) and le(a, j) and le(b, j), "lattice bounds")
            must(neg(j) == inf(neg(a), neg(b)), "Dm")
            u, v = neg(a), neg(b)
            du = r(mul(l(v), l(u))) if reversed_sum else r(mul(l(u), l(v)))
            must(neg(mul(a, b)) == du, "Dp")
            if a != e and b != e:
                must(e not in (m, j, mul(a, b), div(a, b), back(a, b)), "binary irreducibility")
            for c in xs:
                must(mul(mul(a, b), c) == mul(a, mul(b, c)), "associativity")
                must(inf(a, sup(b, c)) == sup(inf(a, b), inf(a, c)), "distributivity")
                must((le(c, a) and le(c, b)) == le(c, m), "infimum")
                must((le(a, c) and le(b, c)) == le(j, c), "supremum")
                must(le(mul(a, b), c) == le(a, div(c, b)) == le(b, back(a, c)), "residuation")


def peel_table(k):
    data = {(0, 0): 0}
    for t in range(1, k + 1):
        for y in range(-t, t + 1):
            data[-t, y] = data[y, -t] = -t
            if y != -t:
                data[t, y] = data[y, t] = t
    return data


def fork_obstruction():
    # Four subsets below the unit, their dual above. The old bottom has two covers.
    down = (0, 1, 2, 3)
    products = [z for z in down if (z & 1) == z and (z & 2) == z and z != 0]
    must(not products, "nine-point meet obstruction")


def finite():
    fork_obstruction()
    check(chain(3, True), True)
    d = diamond()
    check(d, False)
    must(d[2](1, 2) == 0 and d[3](1, 2) == 3, "nonconic diamond")
    for k in (0, 1, 2, 3, 4, 5, 6, 9):
        check(chain(k), True)
        must(all(fuse(a, b) == p for (a, b), p in peel_table(k).items()), "synthesis")
        xs, e, unused1, unused2, p, unused3, unused4, unused5 = chain(k)
        for b in range(-k, 0):
            t = -b
            for x in range(b + 1, t + 1):
                must(p(t, x) == p(x, t) == t, "outer absorber")
                must(p(b, x) == p(x, b) == b, "floor absorber")
            for x, y in itertools.product(range(b + 1, t), repeat=2):
                must(b < p(x, y) < t, "peeling closure")
    return len(xs)


def infinite():
    model = window(3)
    check(model, True)
    a, b = (1, 1, 0), (0, 2, 0)
    must(not order(a, b) and not order(b, a), "incomparable")
    must(meet(a, b) == tr(0, 1) and order(E, meet(a, b)) and meet(a, b) != E, "split")
    must(mult(a, b) != mult(b, a), "noncommutation")
    must(right(right(a)) == b, "noncyclic")
    must(reflect(mult(a, b)) != right(mult(left(reflect(a)), left(reflect(b)))), "order of dual")
    for x in model[0]:
        for j in range(-8, 9):
            for i in range(-8, 9):
                must((val(x, i) <= j) == (i <= val(right(x), j)), "right adjunction")
                must((j <= val(x, i)) == (val(left(x), j) <= i), "left adjunction")
    return len(model[0])


def mutations():
    original = Path(__file__).read_bytes()
    lines = original.splitlines(keepends=True)
    physical = [i for i, line in enumerate(lines) if line.rstrip().endswith(b"# finite cell")]
    must(len(physical) == 49, "cell count")
    total = 0
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp).joinpath("candidate.py")
        for i in physical:
            prefix, valtext = lines[i].split(b"),", 1)[0].rsplit(b", ", 1)
            before = valtext
            suffix = lines[i].split(b"),", 1)[1]
            newval = (int(before) + 4) % 7 - 3
            changed = lines.copy()
            changed[i] = prefix + b", " + str(newval).encode("ascii") + b")," + suffix
            dest.write_bytes(b"".join(changed))
            must(sum(a != b for a, b in zip(lines, dest.read_bytes().splitlines(keepends=True))) == 1, "diff")
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            cp = subprocess.run(cmd + [str(dest), "child"], capture_output=True, check=False)
            must(cp.returncode == 2 and cp.stdout.startswith(b"REJECT:") and not cp.stderr, "survival")
            total += 1
        edits = (
            ("return tr(min(f[0], g[0]), 1)", "return tr(min(f[0], g[0]), -1)"),
            ("return tr(max(f[0], g[0]), -1)", "return tr(max(f[0], g[0]), 1)"),
            ("return f[2] <= g[2]", "return f[2] >= g[2]"),
            ("a, b = val(f, g[0]), val(f, g[1])", "a, b = val(g, f[0]), val(f, g[1])"),
            ("return coord(0), coord(1), -f[2]", "return coord(0), coord(1), f[2]"),
            ("j - f[i] + 1", "j - f[i] - 1"),
            ("(j - f[i]) // 2", "(j - f[i] + 2) // 2"),
            ("-val(f, -1), -f[2]", "-val(f, 1), -f[2]"),
            ("return f[n % 2] + 2", "return f[n % 2] - 2"),
            ("int.__or__, lambda a, b: data[a][b]", "int.__and__, lambda a, b: data[a][b]"),
        )
        for a, b in edits:
            altered = original.replace(a.encode("ascii"), b.encode("ascii"), 1)
            dest.write_bytes(altered)
            must(sum(x != y for x, y in zip(lines, dest.read_bytes().splitlines(keepends=True))) == 1, "edit")
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            cp = subprocess.run(cmd + [str(dest), "other"], capture_output=True, check=False)
            must(cp.returncode == 2 and cp.stdout.startswith(b"REJECT:") and not cp.stderr, "other survival")
            total += 1
    return total


def main():
    if sys.argv[1:] == ["child"]:
        check(chain(3, True), True)
        return
    if sys.argv[1:] == ["other"]:
        check(diamond(), False)
        check(window(1), True)
        return
    must(not sys.argv[1:], "arguments")
    must(finite() == 19, "finite range")
    samples = infinite()
    kills = mutations()
    print("finite: odd chains 1,3,5,7,9,11,13,19; nonconic four-point diamond")
    print("infinite: %d inputs, %d triples; exact untruncated outputs" % (samples, samples ** 3))
    print("physical mathematical mutations rejected: %d" % kills)


if __name__ == "__main__":
    try:
        main()
    except Bad as err:
        print("REJECT:" + str(err))
        sys.exit(2)
