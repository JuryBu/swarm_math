import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

import ast
import itertools
import subprocess
import tempfile
from pathlib import Path


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def rot(a, k, m):
    k = k % m  # M01
    return ((a << k) | (a >> (m - k))) & ((1 << m) - 1)  # M02


def prod(g, h, m):
    a, k = g
    b, l = h
    return (a ^ rot(b, k, m), (k + l) % m)  # M03


def inv(g, m):
    a, k = g
    return (rot(a, -k, m), (-k) % m)  # M04


def base(u, k, m):
    return (u + 2 * k) % (2 * m)  # M05


def dual(c, k, m):
    return rot(c, k, m)  # M06


def pair(a, c):
    return (-1) ** (bin(a & c).count("1") % 2)  # M07


def lift(u, c, k, m):
    return (base(u, k, m), dual(c, k, m))  # M08


def orbit(u, c, m):
    return frozenset(lift(u, c, k, m) for k in range(m))  # M09


def ind(g, c, j, m):
    a, k = g
    dest = (j + k) % m  # M10
    return dest, pair(a, dual(c, dest, m))  # M11


def diag(u, t, j, m):
    return int(base(u, j, m) == t)  # M12


def lamp_coord(c, j):
    return (c >> j) & 1  # M13


def sep(u, c, j, m):
    return int(u != base(0, j, m)) * lamp_coord(c, j)  # M14


def walsh_sum(c, d, m):
    return sum(pair(a, c) * pair(a, d) for a in range(1 << m))  # M29


def bitref(a, k, m):
    return sum(1 << ((j + k) % m) for j in range(m) if a & (1 << j))


def sources(m):
    return tuple(range(2 * m))  # M15


def finite(m):
    units = sources(m)
    group = tuple(itertools.product(range(1 << m), range(m)))
    need(set(units) == set(range(2 * m)), "unit set")
    for g in group:
        a, k = g
        need(rot(a, -k - 1, m) == bitref(a, -k - 1, m), "rotation")
        need(prod(g, inv(g, m), m) == (0, 0) == prod(inv(g, m), g, m), "two inverses")
        ran = {base(u, k, m) for u in units}
        need(ran == set(units), "bisection range")
        for u in units:
            need((base(u, k, m) == u) == (k == 0), "stabilizer")
        for h in group:
            b, l = h
            need(prod(g, h, m) == (a ^ bitref(b, k, m), (k + l) % m), "group multiplication")
            for u in units:
                need(base(base(u, l, m), k, m) == base(u, prod(g, h, m)[1], m), "arrow product")
    for c in range(1 << m):
        for d in range(1 << m):
            need(walsh_sum(c, d, m) == ((1 << m) if c == d else 0), "Fourier point projections")
        for k in range(-m, m):
            need(dual(c, k, m) == bitref(c, k, m), "character transport")
        for a in range(1 << m):
            exp = sum(bool(a & (1 << j)) and bool(c & (1 << j)) for j in range(m))
            need(pair(a, c) == (-1) ** exp, "duality")
        for j in range(m):
            for t in units:
                need(diag(1, t, j, m) == int(t == 1 + 2 * j), "diagonal matrix unit")
        for g in group:
            for h in group:
                for j in range(m):
                    d, s = ind(h, c, j, m)
                    e, t = ind(g, c, d, m)
                    need((e, s * t) == ind(prod(g, h, m), c, j, m), "induced group law")
        # Every matrix unit E_ij is the action of t^(i-j) times the jth base projection.
        for i, j in itertools.product(range(m), repeat=2):
            col = [diag(0, 2 * j, h, m) * ind((0, i - j), c, h, m)[1] for h in range(m)]
            need(col == [int(h == j) for h in range(m)], "unit coefficients")
            need(ind((0, i - j), c, j, m)[0] == i, "matrix unit row")
    space = set(itertools.product(units, range(1 << m)))
    blocks = {orbit(u, c, m) for u, c in space}
    need(len(blocks) == 2 * (1 << m), "number of matrix blocks")
    need(all(len(b) == m for b in blocks) and set.union(*(set(b) for b in blocks)) == space, "partition")
    need(sum(len(b) ** 2 for b in blocks) == len(group) * len(units), "dimension")
    mark = orbit(0, 1, m)
    zero = orbit(0, 0, m) | orbit(1, 0, m)
    need(mark == {(2 * k, 1 << k) for k in range(m)}, "marked phase orbit")
    for u, c in space:
        for j in range(m):
            need(lamp_coord(c, j) == int(c % (2 << j) >= (1 << j)), "bit read")
        zeros = all(sep(u, c, j, m) == 0 for j in range(m))
        need(zeros == ((u, c) in (mark | zero)), "common zero set")
    return len(group), len(blocks)


def circle(a, b):
    return (a % 2, b)  # M16


def turn(z, k):
    return circle(z[0], z[1] + 2 * k)  # M17


def pell(p, q):
    return (3 * p + 4 * q, 2 * p + 3 * q)  # M18


def norm(p, q):
    return p * p - 2 * q * q  # M19


def window(n, h):
    return tuple(int(j == n) for j in range(-h, h + 1))  # M20


def specialize(s):
    # Bit 1 denotes the escaping orbit, bit 2 the zero section, in the closed slice.
    return s | (2 if s & 1 else 0)  # M21


def in_hull(big, small):
    # Inclusion of diagonal vanishing ideals reverses inclusion of their supports.
    return (big & small) == small  # M22


def character_slice(in_y_orbit):
    return 3 if in_y_orbit else 2  # M23


def dense_slice(s):
    return specialize(s) == 3  # M24


def marker_at(k):
    return (turn((0, 0), k), frozenset([k]))  # M25


def in_f(z, lamps):
    if not lamps:
        return True  # M26
    if len(lamps) != 1:
        return False  # M27
    j = next(iter(lamps))
    return z == turn((0, 0), j)  # M28


def restricted():
    for i in range(-10, 11):
        for j in range(-8, 9):
            need(circle(i, j) == (i - 2 * (i // 2), j), "circle quotient")
            need(turn((i % 2, j), -3) == (i % 2, j - 6), "irrational rotation")
    p, q = 1, 0
    for k in range(1, 39):
        old = q
        p, q = pell(p, q)
        need(p * p - 2 * q * q == 1 and q > old and q % 2 == 0 and p % 2 == 1, "Pell approximant")
        need(norm(p, q) == 1 and norm(0, 2) == -8, "Pell form")
        need(q >= 2 ** k and p > q, "escaping near half-turn")
    for h in range(11):
        for n in range(-19, 20):
            w = window(n, h)
            need(len(w) == 2 * h + 1 and sum(w) == int(abs(n) <= h), "finite cylinder")
            if abs(n) <= h:
                need(w[n + h] == 1, "visible marker")
        for n in range(-8, 9):
            z, s = marker_at(n)
            need((z, s) == ((0, 2 * n), {n}), "exact marker graph")
            for state in [frozenset(), s, {-5, 5}]:
                for u in [(1, n), z, (0, 2 * n + 2)]:
                    correct = not state or state == {n} and u == (0, 2 * n)
                    need(in_f(u, state) == correct, "zero section or marked point")
    for s in range(4):
        need(specialize(s) == [0, 3, 2, 3][s], "two-point closure")
        need(dense_slice(s) == bool(s % 2), "density in closed slice")
    for a in range(4):
        for b in range(4):
            need(in_hull(a, b) == all(not (b & j) or (a & j) for j in [1, 2]), "reverse order")
    need(character_slice(False) == 2 and character_slice(True) == 3, "actual orbit versus quasi-orbit")
    need(not dense_slice(character_slice(False)), "not relatively dense")


def math_tests():
    a, b = finite(3)
    need((a, b) == (24, 16), "finite model size")
    restricted()


# Each entry replaces only the executable expression on one labeled source line.
BAD = [
    "k = 0",
    "return a",
    "return (a ^ b, (k + l) % m)",
    "return (a, (-k) % m)",
    "return (u + k) % (2 * m)",
    "return rot(c, -k, m)",
    'return (-1) ** (bin(a | c).count("1") % 2)',
    "return (base(u, k, m), c)",
    "return frozenset(lift(u, c, k, m) for k in range(m - 1))",
    "dest = (j - k) % m",
    "return dest, pair(a, dual(c, j, m))",
    "return int(base(u, -j, m) == t)",
    "return (c >> (j + 1)) & 1",
    "return int(u == base(0, j, m)) * lamp_coord(c, j)",
    "return tuple(range(2 * m - 1))",
    "return (a % 3, b)",
    "return circle(z[0], z[1] + k)",
    "return (3 * p + 2 * q, 2 * p + 3 * q)",
    "return p * p - q * q",
    "return tuple(int(j == n) for j in range(-h, h))",
    "return s",
    "return (big & small) == big",
    "return 3",
    "return s == 3",
    "return (turn((1, 0), k), frozenset([k]))",
    "return False",
    "return True",
    "return z != turn((0, 0), j)",
    "return sum(pair(a, c) + pair(a, d) for a in range(1 << m))",
]


def audit():
    path = Path(__file__)
    raw = path.read_bytes()
    src = raw.decode("ascii")
    lines = src.splitlines()
    need(src.endswith("\n") and "\r" not in src and max(map(len, lines)) <= 115, "source format")
    for t in ast.walk(ast.parse(src)):
        need(not isinstance(t, (ast.Div, ast.Assert)), "source AST")
        need(not isinstance(t, ast.Constant) or isinstance(t.value, (str, bytes, int, type(None))), "number")
    need(sys.flags.no_site and sys.dont_write_bytecode, "run with -B -S")
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as d:
        for i, bad in enumerate(BAD, 1):
            tag = "  # M%02d" % i
            loc = [j for j, line in enumerate(lines) if line.endswith(tag)]
            need(len(loc) == 1, "unambiguous mutation target")
            pos = loc[0]
            copy = list(lines)
            line = lines[pos]
            copy[pos] = line[:len(line) - len(line.lstrip())] + bad + tag
            need(sum(a != b for a, b in zip(lines, copy)) == 1, "one physical line changed")
            file = Path(d, "m%02d.py" % i)
            file.write_bytes(("\n".join(copy) + "\n").encode("ascii"))
            cmd = [sys.executable] + flags + [str(file), "--child", str(sys.flags.optimize)]
            r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            need((r.returncode, r.stdout, r.stderr) == (23, b"math rejection\n", b""), "mutant %d" % i)


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--child":
        need(sys.flags.no_site and sys.dont_write_bytecode and sys.flags.optimize == int(sys.argv[2]), "flags")
        try:
            math_tests()
        except ValueError:
            print("math rejection")
            return 23
        return 0
    math_tests()
    audit()
    print("Finite quotient: 24 elements, 6 units, 16 full 3x3 blocks; exact signed-action laws.")
    print("Marker cylinders and two-point specialization checked; 38 Pell returns.")
    print("29/29 one-line mathematical mutants rejected in fresh matching-mode subprocesses.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
