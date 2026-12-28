import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

import ast
import itertools
import math
import os
import subprocess
import tempfile
from fractions import Fraction


class Failure(Exception):
    pass


def check(condition, name):
    if not condition:
        raise Failure(name)


def bit(a, j):
    return (a >> j) & 1


def rot(a, k, m):
    j = k % m
    return ((a << j) | (a >> (m - j))) & ((1 << m) - 1)


def chi(a, c):
    parity = bin(a & c).count("1") % 2
    return 1 - 2 * parity


def mult(g, h, m):
    a, k = g
    b, n = h
    return a ^ rot(b, k, m), (k + n) % m


def invert(g, m):
    a, k = g
    return rot(a, -k, m), (-k) % m


def action(z, n, m):
    return (z + 2 * n) % (2 * m)


def group(m):
    lamps = range(1 << m)
    G = list(itertools.product(lamps, range(m)))
    idx = {g: i for i, g in enumerate(G)}
    table = [[idx[mult(g, h, m)] for h in G] for g in G]
    for a, k in G:
        for j in range(m):
            check(bit(rot(a, k, m), j) == bit(a, (j - k) % m), "lamp coordinate")
        g = a, k
        check(mult(g, invert(g, m), m) == (0, 0) == mult(invert(g, m), g, m), "two-sided inverse")
        for h in G:
            b, n = h
            v, u = mult(g, h, m)
            check(u == (k + n) % m, "cyclic addition")
            for j in range(m):
                check(bit(v, j) == bit(a, j) ^ bit(b, (j - k) % m), "semidirect product")
            for z in range(2 * m):
                check(action(z, u, m) == action(action(z, n, m), k, m), "action law")
    for z in range(2 * m):
        check(action(z, 1, m) == (z + 2) % (2 * m), "order-m action on 2m points")
        check(len({action(z, n, m) for n in range(m)}) == m, "base periods")
    for i, j, k in itertools.product(range(len(G)), repeat=3):
        check(table[table[i][j]][k] == table[i][table[j][k]], "associativity")


def walsh(m):
    lamps = range(1 << m)
    for a in lamps:
        check(chi(a, a) == (-1) ** sum(bit(a, j) for j in range(m)), "diagonal character")
        for b in lamps:
            check(chi(a, b) == (-1) ** sum(bit(a, j) * bit(b, j) for j in range(m)), "bit pairing")
            inner = sum(chi(a, x) * chi(b, x) for x in lamps)
            check(inner == len(lamps) * int(a == b), "Walsh orthogonality")
            for t in range(-m, m + 1):
                lhs = chi(a, rot(b, t, m))
                rhs = chi(rot(a, -t, m), b)
                check(lhs == rhs, "dual action")
                word = mult(mult((0, -t), (a, 0), m), (0, t), m)
                check(word == (rot(a, -t, m), 0), "coset conjugation")
    check(chi(1, rot(1, 1, m)) != chi(2, rot(1, 1, m)), "one-step orientation")


# Signed permutation matrices: column j is s_j times basis vector perm_j.
def matrix(g, c, m):
    a, k = g
    return tuple(((j + k) % m, chi(a, rot(c, j + k, m))) for j in range(m))


def compose(g, h):
    return tuple((g[i][0], s * g[i][1]) for i, s in h)


def diagonal(p, q, j, c, base, m):
    return int(p == action(base, j, m) and q == rot(c, j, m))


def model(m):
    lamps = range(1 << m)
    G = list(itertools.product(lamps, range(m)))
    pairs = list(itertools.product(range(2 * m), lamps))
    reps = list(itertools.product(range(2), lamps))
    points = set()
    units = set()
    ident = tuple((i, 1) for i in range(m))
    for base, c in reps:
        op = {g: matrix(g, c, m) for g in G}
        check(op[0, 0] == ident, "identity matrix")
        for g in G:
            a, k = g
            check(compose(op[g], op[invert(g, m)]) == ident, "unitarity")
            # All columns, all pairs of generators/group elements: exact signed matrix multiplication.
            for h in G:
                check(compose(op[g], op[h]) == op[mult(g, h, m)], "matrix representation")
            for j in range(m):
                r, s = op[g][j]
                check(r == (j + k) % m, "coset row")
                check(s == chi(rot(a, -r, m), c), "signed permutation coefficient")
                for w in (0, 1, action(base, r, m)):
                    check((w == action(base, j, m)) == (action(w, k, m) == action(base, r, m)), "C(X) covariance")
        for j in range(m):
            z, d = action(base, j, m), rot(c, j, m)
            check((z, d) not in points, "distinct orbit labels")
            points.add((z, d))
            for a in lamps:
                # U diag(u_a) U* on delta_j evaluates u_a at the preceding orbit point.
                lhs = compose(compose(op[0, 1], op[a, 0]), op[0, m - 1])[j][1]
                check(lhs == chi(rot(a, 1, m), d), "lamp covariance")
            mask = [diagonal(z, d, i, c, base, m) for i in range(m)]
            check(mask == [int(i == j) for i in range(m)], "diagonal point projections")
            for k in range(m):
                i = op[0, k][j][0]
                units.add((base, c, i, j))
        # Orthogonality across inequivalent blocks: disjoint joint diagonal spectra (points test).
    check(points == set(pairs), "partition of E")
    for p, q in pairs:
        # Inverse Walsh polynomial evaluated on every fiber, not a numerical transform.
        for d in lamps:
            mass = sum(chi(a, q) * chi(a, d) for a in lamps)
            check(Fraction(mass, len(lamps)) == int(q == d), "Fourier point projection")
    # U^k e_(z,d) yields each single-entry matrix in precisely one block; hence commutants scalar.
    target = {(b, c, i, j) for b, c in reps for i in range(m) for j in range(m)}
    check(units == target, "full matrix blocks")
    basis = 2 * m * len(G)
    count = len(reps) * m * m
    check(count == len(units) == basis == {3: 144, 4: 512}[m], "Wedderburn dimension")
    return len(reps), basis


def lamp_projection(mark, m):
    return Fraction(1 - chi(mark, 1), 2)


def separator(w, d, j, m):
    yj = action(0, j, m)
    return int(w != yj) * bit(d, j)


def witnesses(m):
    for w, d in itertools.product(range(2 * m), range(1 << m)):
        check(lamp_projection(d, m) == bit(d, 0), "p0 projection")
        for j in range(m):
            s = separator(w, d, j, m)
            if d == 0 or any((w, d) == (action(0, i, m), 1 << i) for i in range(m)):
                check(s == 0, "separator vanishes on marked orbit and zero section")
            if w % 2 == 1 and bit(d, j):
                check(s == 1, "separator detects nonzero off orbit")
    check(lamp_projection(0, m) == 0 and lamp_projection(1, m) == 1, "strict witness")


# No periodic wrap: supports in Z. Check the infinite word formulas independently of finite quotients.
def translate(A, n):
    return frozenset(a + n for a in A)


def word(g, h):
    a, n = g
    b, k = h
    return a ^ translate(b, n), n + k


def inf_sign(a, c):
    return (-1) ** len(a & c)


def circle_distance(d, b):
    # Distance of d*sqrt(2) + b/2 from Z, encoded as (u + v*sqrt(2))/2.
    root = math.isqrt(8 * d * d)
    lower = root if d >= 0 else -root - 1
    near = (lower + b + 1) // 2
    u, v = b - 2 * near, 2 * d
    sign = 1 if u + lower >= 0 else -1
    return sign * u, sign * v


def nonnegative(u, v):
    if v < 0:
        return u >= 0 and u * u >= 2 * v * v
    return u >= 0 or 2 * v * v >= u * u


def infinite():
    # A finite separating family of exact character/word tests; the report gives the universal proof.
    supps = [frozenset(a for a, bitval in zip((-9, -1, 0, 6), bs) if bitval)
             for bs in itertools.product((0, 1), repeat=4)]
    for a, b in itertools.product(supps, repeat=2):
        for j in (-9, -1, 0, 1, 6):
            w, k = word((a, j), (b, -j))
            check(k == 0 and (w ^ a) == frozenset(x + j for x in b), "infinite word")
            conjugate = word(word((frozenset(), -j), (a, 0)), (frozenset(), j))
            check(conjugate == (frozenset(x - j for x in a), 0), "infinite conjugation")
            check(inf_sign(a, translate(b, j)) == inf_sign(conjugate[0], b), "infinite dual shift")
    # h_j(w) = circle distance to j*sqrt(2); both values and signs are tested in the quadratic field.
    for n, j, b in itertools.product(range(-16, 17), range(-16, 17), range(2)):
        u, v = circle_distance(n - j, b)
        check(nonnegative(u, v) and nonnegative(1 - u, -v), "circle distance in [0,1/2]")
        check((u, v) == (0, 0) if n == j and b == 0 else (u, v) != (0, 0), "rotation zero set")
        check(v in (2 * (n - j), -2 * (n - j)), "quadratic distance coefficient")
        for d_j in (0, 1):
            witness = u * d_j, v * d_j
            if d_j == 0 or (b == 0 and n == j):
                check(witness == (0, 0), "infinite separator vanishes")
            if b == 1 and d_j == 1:
                check(witness != (0, 0), "infinite separator off orbit")


def pell(p, q):
    return p + 2 * q, p + q


def rotation():
    # Grid n*p/q hits all residues. Each n<q moves by <1/q when p/q is replaced by sqrt(2).
    # Thus its irrational orbit segment is a 3/(2q)-net in the circle metric.
    p, q = 1, 1
    old = 0
    for i in range(14):
        norm = p * p - 2 * q * q
        check(norm == (-1) ** (i + 1), "Pell alternating norm")
        check(q > old and math.gcd(p, q) == 1, "denominators grow")
        check({(n * p) % q for n in range(q)} == set(range(q)), "rational grid covers")
        # Check both ends of the strict irrational enclosure using only integer squares.
        check((p * q - 1) ** 2 < 2 * q ** 4 < (p * q + 1) ** 2, "convergent enclosure")
        old = q
        p, q = pell(p, q)
    # 2*n*sqrt(2)=2*k+1 would give 8*n^2=(2*k+1)^2, impossible mod 8.
    residues_even_side = {(8 * n * n) % 8 for n in range(8)}
    residues_odd_side = {((2 * k + 1) ** 2) % 8 for k in range(8)}
    check(residues_even_side == {0} and residues_odd_side == {1}, "orbit separation modulo eight")


def hull(points):
    # Ideals represented by inclusion masks: I_F=0, I_Z=1 in the restricted algebra.
    # Empty intersection is the whole algebra (3); ordering is subset of bits.
    meet = 3
    for p in points:
        meet &= p
    return frozenset(p for p in (0, 1) if (meet & p) == meet)


def topology():
    f, z = 0, 1
    listed = (frozenset(), frozenset({f}), frozenset({z}), frozenset({f, z}))
    whole = listed[-1]
    check(tuple(hull(a) for a in listed) == (listed[0], whole, listed[2], whole), "closure table")
    closed = [a for a in listed if hull(a) == a]
    check(set(closed) == {listed[0], listed[2], whole}, "closed sets")
    check(hull({z}) != whole and hull({f}) == whole, "specialization direction")
    very = [a for a in listed if all(hull(a & b) & b == b for b in closed)]
    check(very == [whole], "relative density on all closed subsets")


# Each of these substitutions changes exactly one real computation on one physical source line.
MUTANTS = (
    ("i", "frozenset(a + n for a in A)", "frozenset(a - n for a in A)"),
    ("i", "return a ^ translate(b, n)", "return a | translate(b, n)"),
    ("i", "root = math.isqrt(8 * d * d)", "root = math.isqrt(2 * d * d)"),
    ("g", "return (a >> j) & 1", "return (a >> (j + 1)) & 1"),
    ("g", "j = k % m", "j = (-k) % m"),
    ("g", "(a >> (m - j))", "(a >> m)"),
    ("g", "a ^ rot(b, k, m),", "a | rot(b, k, m),"),
    ("g", "(k + n) % m", "(k - n) % m"),
    ("g", "return rot(a, -k, m),", "return rot(a, k, m),"),
    ("g", "(-k) % m", "k % m"),
    ("g", "(z + 2 * n) %", "(z + n) %"),
    ("w", "parity = bin(a & c)", "parity = bin(a | c)"),
    ("w", "return 1 - 2 * parity", "return 1 - parity"),
    ("w", "lhs = chi(a, rot(b, t, m))", "lhs = chi(a, rot(b, -t, m))"),
    ("w", "rhs = chi(rot(a, -t, m), b)", "rhs = chi(rot(a, t, m), b)"),
    ("w", "((0, -t), (a, 0), m)", "((0, t), (a, 0), m)"),
    ("m", "((j + k) % m, chi(", "((j - k) % m, chi("),
    ("m", "rot(c, j + k, m)))", "rot(c, j, m)))"),
    ("m", "g[i][0], s * g[i][1]", "g[i][0], g[i][1]"),
    ("m", "return int(p == action", "return int(p != action"),
    ("m", "and q == rot(c, j, m))", "and q != rot(c, j, m))"),
    ("m", "units.add((base, c, i, j))", "units.add((base, c, j, j))"),
    ("m", "basis = 2 * m * len(G)", "basis = m * len(G)"),
    ("m", "count = len(reps) * m * m", "count = len(reps) * m"),
    ("s", "1 - chi(mark, 1)", "1 + chi(mark, 1)"),
    ("s", "yj = action(0, j, m)", "yj = action(1, j, m)"),
    ("s", "int(w != yj) * bit(d, j)", "int(w != yj) * bit(d, (j + 1) % m)"),
    ("r", "return p + 2 * q, p + q", "return p + q, p + q"),
    ("r", "norm = p * p - 2 * q * q", "norm = p * p + 2 * q * q"),
    ("r", "((2 * k + 1) ** 2)", "((2 * k) ** 2)"),
    ("t", "meet = 3", "meet = 1"),
    ("t", "meet &= p", "meet |= p"),
    ("t", "if (meet & p) == meet)", "if (meet & p) == p)"),
)


def suite(key):
    if key == "i":
        infinite()
    elif key == "r":
        rotation()
    elif key == "t":
        topology()
    else:
        choose = {"g": group, "w": walsh, "m": model, "s": witnesses}
        for m in (3, 4):
            choose[key](m)


def edits(source, old, new):
    before, after = source.split("MUTANTS = (", 1)
    lines = before.splitlines(keepends=True)
    match = [i for i, val in enumerate(lines) if old in val and not val.lstrip().startswith("check(")]
    check(len(match) == 1, "ambiguous mutation: " + old)
    i = match[0]
    lines[i] = lines[i].replace(old, new, 1)
    return "".join(lines) + "MUTANTS = (" + after


def audit():
    with open(__file__, "rb") as f:
        data = f.read()
    source = data.decode("ascii")
    check(b"\r" not in data and data.endswith(b"\n"), "encoding")
    check(max(map(len, data.splitlines())) <= 115, "line length")
    forbidden = (ast.Assert, ast.Div)
    for n in ast.walk(ast.parse(source)):
        check(not isinstance(n, forbidden), "forbidden operator")
        check(not isinstance(n, ast.Constant) or not isinstance(n.value, float), "noninteger literal")
    for key in "igwmsrt":
        suite(key)
    child_count = 0
    changed_lines = set()
    with tempfile.TemporaryDirectory() as directory:
        for number, (key, old, new) in enumerate(MUTANTS, 1):
            modified = edits(source, old, new)
            diff = [i for i, (s, t) in enumerate(zip(source.splitlines(), modified.splitlines())) if s != t]
            check(len(diff) == 1, "one physical line")
            changed_lines.add(diff[0])
            filename = os.path.join(directory, "mutant_" + str(number) + ".py")
            with open(filename, "wb") as f:
                f.write(modified.encode("ascii"))
            for mode in (0, 1):
                args = [sys.executable, "-B", "-S"] + (["-O"] if mode else [])
                run = subprocess.run(args + [filename, "--worker", key, str(mode)], capture_output=True)
                check(run.returncode == 19 and not run.stderr, "mutant survival or crash: " + str(number))
                check(run.stdout.startswith(b"KILLED: "), "semantic failure required")
                child_count += 1
    check(len(MUTANTS) >= 25 and len(changed_lines) >= 25, "mutation variety")
    print("m=3: 16 irreducible 3 by 3 blocks, dimension 144; m=4: 32 four by four blocks, dimension 512.")
    print("Exact group, matrices, Walsh, covariance, projection, Pell and two-point topology: PASS.")
    print("Physical variants: %d; distinct source lines: %d; both-mode kills: %d." %
          (len(MUTANTS), len(changed_lines), child_count))


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "--worker":
        f = sys.flags
        if (f.dont_write_bytecode, f.no_site, f.optimize) != (1, 1, int(sys.argv[3])):
            sys.exit(23)
        try:
            suite(sys.argv[2])
        except Failure as exc:
            print("KILLED: " + str(exc))
            sys.exit(19)
    else:
        try:
            audit()
        except Failure as exc:
            print("FAIL: " + str(exc))
            sys.exit(1)
