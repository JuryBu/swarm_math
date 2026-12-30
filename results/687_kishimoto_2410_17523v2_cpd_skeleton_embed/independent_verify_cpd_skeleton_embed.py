"""Finite exact checks supporting the accompanying mathematical audit."""
import ast
import hashlib
from itertools import product
from fractions import Fraction
from math import comb
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failed(Exception):
    pass


def check(value, name):
    if not value:
        raise Failed(name)


def reduce_terms(terms, cap):
    answer = {}
    for (i, j), c in terms.items():
        if i > cap:
            continue
        if j > 0:
            c %= 2
        if c:
            answer[i, j] = c
    return answer


def next_row(row):
    return [a + b for a, b in zip([0] + row, row + [0])]


def algebra():
    check(reduce_terms({(0, 0): 6, (1, 0): -3, (0, 1): -5, (2, 0): 9}, 1)
          == {(0, 0): 6, (1, 0): -3, (0, 1): 1}, "integral quotient")
    row = [1, 1]
    pure = []
    for d in range(1, 256):
        row = next_row(row)
        check(row == [comb(d + 1, i) for i in range(d + 2)], "Euler sequence powers")
        cap = d // 2
        terms = {(i, d - i): row[i] for i in range(d + 1)}
        check(terms.get((d, 0)) == d + 1 and len(terms) == d + 1, "full top class")
        reduced = reduce_terms(terms, cap)
        bits = d + 1
        expected = {(i, d - i): 1 for i in range(d // 2 + 1) if (i & bits) == i}
        check(reduced == expected, "binary product independent expansion")
        if reduced == {(0, d): 1}:
            pure.append(d)
        elif d % 2:
            mixed = ["x^%d*z^%d" % (i, j) for i, j in sorted(reduced) if i]
            print("odd d=%d mixed=" % d + "+".join(mixed))
    check(pure == [(1 << k) - 1 for k in range(1, 9)], "pure degrees through 255")
    print("pure d:", *pure)


def faces(facets):
    return sorted({i for f in facets for i in range(1, f + 1) if i & f == i})


def weight(mask):
    return bin(mask).count("1")


def below(c, e):
    return c != e and c[0] & e[0] == c[0] and c[1] & e[1] == c[1]


def all_flags(cells):
    def ending(c):
        yield (c,)
        for p in cells:
            if below(p, c):
                for q in ending(p):
                    yield q + (c,)
    return {q for c in cells for q in ending(c)}


def chains_by_rank(cells):
    # Separate oracle: descending deletion from each cell, via linear extensions by dimension.
    hist = {}
    for a, b in sorted(cells, key=lambda c: weight(c[0]) + weight(c[1])):
        h = [1]
        for (p, q), g in hist.items():
            if (p | a, q | b) != (a, b):
                continue
            while len(h) <= len(g):
                h.append(0)
            for k, n in enumerate(g):
                h[k + 1] += n
        hist[a, b] = h
    return [sum(h[k] for h in hist.values() if len(h) > k) for k in range(max(map(len, hist.values())))]


def flip(flag):
    return tuple((b, a) for a, b in flag)


def flag_audit(facets):
    ff = faces(facets)
    cells = list(product(ff, repeat=2))
    flags = all_flags(cells)
    dim = max(map(weight, facets)) - 1
    bound = 2 * dim
    bins = [0] * (2 * dim + 1)
    fixed = set()
    orbits = set()
    for q in flags:
        n = len(q) - 1
        check(0 <= n <= bound, "relative degree bound")
        bins[n] += 1
        t = flip(q)
        check(t in flags and flip(t) == q, "swap on flags")
        ranks = [weight(a) + weight(b) - 2 for a, b in q]
        check(all(x < y for x, y in zip(ranks, ranks[1:])), "strict ranks")
        stable = frozenset(q) == frozenset(t)
        diagonal = all(a == b for a, b in q)
        check(stable == diagonal and (t == q) == diagonal, "fixed locus")
        if stable:
            fixed.add(q)
        else:
            orbits.add(min(q, t))
    check(bins == chains_by_rank(cells) and len(bins) == bound + 1, "all flag ranks")
    diagcells = [(a, a) for a in ff]
    check(fixed == all_flags(diagcells), "diagonal triangulation")
    check(len(fixed) + 2 * len(orbits) == len(flags), "free orbit count")
    print("flags", facets, "by_dimension", bins, "diagonal", len(fixed), "free_orbits", len(orbits))


def support(u):
    return sum(1 << i for i, a in enumerate(u) if a > 0)


def deleted_cells(ff):
    return {(a, b) for a in ff for b in ff if (a & b) == 0}


def homotopy(u, v, t):
    q = tuple(min(a, b) for a, b in zip(u, v))
    mass = 1 - t * sum(q)
    check(mass > 0, "positive normalizing mass")
    scale = Fraction(mass.denominator, mass.numerator)
    a = tuple((x - t * m) * scale for x, m in zip(u, q))
    b = tuple((x - t * m) * scale for x, m in zip(v, q))
    return a, b


def deleted_audit(facets, vertices):
    ff = faces(facets)
    dd = deleted_cells(ff)
    coords = list(product(range(4), repeat=vertices))
    points = [tuple(Fraction(y, 3) for y in x) for x in coords if sum(x) == 3 and support(x) in ff]
    by_carrier = {(support(u), support(v)) for u in points for v in points
                  if all(x * y == 0 for x, y in zip(u, v))}
    check(dd == by_carrier, "combinatorial deleted carriers")
    count = 0
    for u, v in product(points, repeat=2):
        if u == v:
            continue
        for t in (Fraction(0), Fraction(1, 3), Fraction(2, 3), Fraction(1)):
            a, b = homotopy(u, v, t)
            check(sum(a) == sum(b) == 1 and min(a + b) >= 0, "barycentric coordinates")
            check(support(a) & support(u) == support(a) and support(b) & support(v) == support(b), "carrier")
            check(a != b and homotopy(v, u, t) == (b, a), "ordered pair off diagonal and swap")
            if t == 0 or (support(u), support(v)) in dd:
                check((a, b) == (u, v), "start and strong fixation")
            m = sum(min(x, y) for x, y in zip(u, v))
            check(all((p - q) * (1 - t * m) == x - y for p, q, x, y in zip(a, b, u, v)), "difference")
            if t == 1:
                check((support(a), support(b)) in dd, "endpoint disjoint")
            count += 1
    print("deleted", facets, "ordered_cells", len(dd), "grid_homotopy_tests", count)


def exist(d, m):
    return 2 * m >= 3 * (d + 1)


def classify(d, m):
    return 2 * m >= 3 * d + 4


def swap_cell(p, q):
    return (-1) ** (p * q)


def antipodal(m):
    return (-1) ** m


def diagonal(d):
    return {(i, d - i): 1 for i in range(d + 1)}


def pair(d, diag, p, q):
    return sum(c for (i, j), c in diag.items() if i + p == d and j + q == d)


def lattice_certificate(d, diag):
    # Lift the fixed-point Z/2 coordinate to Z. Image is generated by u and v=(0,2).
    slice_value = pair(d, diag, d, 0)
    fixed_value = reduce_terms({(0, d): comb(d + 1, 0)}, 0).get((0, d), 0)
    period = 2
    target_slice = int(d == 0)
    target_fixed = reduce_terms({(0, d): 1}, 0).get((0, d), 0)
    index = abs(slice_value * period)
    minor = slice_value * target_fixed - target_slice * fixed_value
    return (slice_value, fixed_value, index, minor)


def geometry():
    for d in range(1, 256):
        m = 2 * d
        check(exist(d, m) == (d >= 3) and classify(d, m) == (d >= 4), "metastable endpoints")
        check(antipodal(m) == 1 and antipodal(m + 1) == -1, "sphere degree")
        check(swap_cell(d, d) == (1 if d % 2 == 0 else -1), "oriented d-cell switch")
        diag = diagonal(d)
        # Products of complementary test duals characterize the diagonal, including the point slice.
        for p in range(d + 1):
            check(pair(d, diag, p, d - p) == 1, "diagonal intersection")
        check(pair(d, diag, d, 0) == 1 and pair(d, diag, d, 1) == 0, "point slice")
        # The two evaluation maps send a*delta to (a, a mod 2) and z^d to (0,1).
        # First coordinate: ordinary intersection. Second: restriction to a fixed point.
        a, b, index, minor = lattice_certificate(d, diag)
        check((a, b) == (1, 1) and index == 2 and minor % index == 1, "Thom kernel lattice certificate")
    print("d=2 existence gate false (FKT counterexample); d=3 equality true, classification gate false")
    print("integral point-slice pairing 1; no integer multiple of diagonal maps to (0,1)")


def main_run():
    geometry()
    for facets in ([1], [3], [3, 6, 5], [7], [7, 14]):
        flag_audit(facets)
    for f, n in (([3], 2), ([7], 3), ([3, 6, 5], 3), ([7, 14], 4)):
        deleted_audit(f, n)
    algebra()
    print("PASS")


def mode():
    return (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)


def flags():
    b, s, o = mode()
    return (["-B"] if b else []) + (["-S"] if s else []) + (["-" + "O" * o] if o else [])


MUTATIONS = [
    ("if i > cap:", "if i >= cap:"),
    ("if j > 0:", "if j >= 0:"),
    ("c %= 2", "c %= 3"),
    ("return [a + b for", "return [a - b for"),
    ("cap = d // 2", "cap = (d - 1) // 2"),
    ("range(d + 1)}", "range(d)}"),
    ("bits = d + 1", "bits = d"),
    ("if i & f == i}", "if i & f == f}"),
    ("c[1] & e[1] == c[1]", "c[1] == e[1]"),
    ("yield q + (c,)", "yield q"),
    ("return tuple((b, a)", "return tuple((a, b)"),
    ("bound = 2 * dim", "bound = dim"),
    ("diagonal = all(a == b", "diagonal = any(a == b"),
    ("orbits.add(min(q, t))", "orbits.add(q)"),
    ("fixed.add(q)", "fixed.update(())"),
    ("bins[n] += 1", "bins[n] += 2"),
    ("if (a & b) == 0}", "if (a & b) != 0}"),
    ("if a > 0)", "if a >= 0)"),
    ("q = tuple(min(a, b)", "q = tuple(max(a, b)"),
    ("mass = 1 - t * sum(q)", "mass = 1 + t * sum(q)"),
    ("(x - t * m) * scale for x, m in zip(u, q)", "(x + t * m) * scale for x, m in zip(u, q)"),
    ("(x - t * m) * scale for x, m in zip(v, q)", "(x - m) * scale for x, m in zip(v, q)"),
    ("return 2 * m >= 3 * (d + 1)", "return 2 * m > 3 * (d + 1)"),
    ("return 2 * m >= 3 * d + 4", "return 2 * m >= 3 * d + 3"),
    ("return (-1) ** (p * q)", "return (-1) ** (p + q)"),
    ("return (-1) ** m", "return (-1) ** (m - 1)"),
    ("period = 2", "period = 1"),
    ("target_slice = int(d == 0)", "target_slice = 1"),
    ("target_fixed = reduce_terms({(0, d): 1}", "target_fixed = reduce_terms({(0, d): 2}"),
    ("return {(i, d - i): 1", "return {(i, d - i): 2"),
    ("if i + p == d and j + q == d", "if i + p == d or j + q == d"),
]


def mutate():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    stop = lines.index("MUTATIONS = [\n")
    prefix = "child mode=" + repr(mode())
    with tempfile.TemporaryDirectory(prefix="equivariant-audit-") as tmp:
        for old, new in MUTATIONS:
            hits = [j for j, line in enumerate(lines[:stop]) if old in line]
            # The Euler row and the independent diagonal are distinct formulae.
            if old == "range(d + 1)}":
                hits = [j for j in hits if "terms =" in lines[j]]
            check(len(hits) == 1, "unique physical site: " + old)
            j = hits[0]
            changed = list(lines)
            changed[j] = changed[j].replace(old, new)
            check(sum(x != y for x, y in zip(lines, changed)) == 1, "one physical line")
            data = "".join(changed).encode("ascii")
            ast.parse(data)
            path = Path(tmp).joinpath("variant.py")
            path.write_bytes(data)
            r = subprocess.run([sys.executable] + flags() + [str(path), "--child"], capture_output=True)
            logs = r.stdout.decode("ascii").splitlines()
            good = (r.returncode == 41 and not r.stderr and logs and logs[0] == prefix
                    and logs[-1].startswith("KILLED "))
            check(good, "survived or infrastructure error: " + old + " " + str(r.stderr[:100]))
            print("line=%d sha256=%s %s" % (j + 1, hashlib.sha256(data).hexdigest(), logs[-1]))
    print("verified child mode", mode(), "mathematical mutants killed", len(MUTATIONS))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif sys.argv[1:] in ([], ["--child"]):
            if sys.argv[1:]:
                print("child mode=" + repr(mode()))
            main_run()
        else:
            raise Failed("unknown mode")
    except Failed as e:
        print(("KILLED " if sys.argv[1:] == ["--child"] else "FAIL ") + str(e))
        sys.exit(41)
