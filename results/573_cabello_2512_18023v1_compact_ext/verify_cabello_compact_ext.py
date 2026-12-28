import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

import ast
import itertools
import os
import subprocess
import tempfile
from pathlib import Path


class Failed(Exception):
    pass


def check(value, label):
    if not value:
        raise Failed(label)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))  # M01


def trans(a):
    return tuple(tuple(col) for col in zip(*a))  # M02


def mul(a, b):
    cols = trans(b)  # M03
    return tuple(tuple(dot(row, c) for c in cols) for row in a)


def plus(a, b):
    return tuple(tuple(x + y for x, y in zip(r, s)) for r, s in zip(a, b))  # M04


def vec(a, x):
    return tuple(dot(row, x) for row in a)  # M05


def norm1(x):
    return sum(abs(v) for v in x)  # M06


def normmax(x):
    return max(abs(v) for v in x)  # M07


def cube(d):
    return tuple(itertools.product((-1, 1), repeat=d))  # M08


def second(a, b):
    return sum(x*x + y*y for x, y in zip(a, b))  # M09


def fourth(a, b):
    mag = [x*x + y*y for x, y in zip(a, b)]
    real = sum(x*x - y*y for x, y in zip(a, b))  # M10
    imag = sum(2*x*y for x, y in zip(a, b))  # M11
    diag = sum(t*t for t in mag)  # M12
    return 2*sum(mag)**2 + real**2 + imag**2 - 2*diag  # M13


def avg_diagonal(signs, atoms):
    return sum(dot(s, u) for s, u in zip(signs, atoms))  # M14


def cube_checks():
    count = 0
    for d in range(1, 8):
        signs = cube(d)
        m = 2**d
        check(len(set(signs)) == m, "cube-cardinality")
        for k in range(1, 20):
            a = tuple(((i+3)*k+i*i) % 11-5 for i in range(d))
            b = tuple(((i+2)*k*k-2*i) % 9-4 for i in range(d))
            vals = [(sum(x*z for x, z in zip(a, s)), sum(y*z for y, z in zip(b, s))) for s in signs]
            q2 = sum(x*x+y*y for x, y in vals)
            q4 = sum((x*x+y*y)**2 for x, y in vals)
            check(q2 == m*second(a, b), "second-moment")
            check(q4 == m*fourth(a, b), "fourth-moment")
            check(m*q4 <= 3*q2*q2, "fourth-moment-bound")
            l = sum(abs(x) for x, _ in vals)
            check(m*m*sum(x*x for x in a) <= 3*l*l, "real-first-moment")
            count += 1
        for k in (1, 2, 5):
            atoms = tuple(tuple(k*v for v in s) for s in signs)
            check(avg_diagonal(signs, atoms) == m*d*k, "trace-certificate")
            check(max(norm1(u) for u in atoms) == d*k, "extension-sharpness")
            check(mul(trans(signs), atoms) == tuple(tuple(m*k*(i == j) for j in range(d))
                                                   for i in range(d)), "cube-coefficient-equations")
    return count


def block_dimension(m):
    return m**4  # M15


def weight_den(m):
    return m**3  # M16


def lower(d, w):
    return (d, w)  # M17


def local_bounds():
    for m in range(1, 65):
        d = block_dimension(m)
        w = weight_den(m)
        a, b = lower(d, w)
        check(a == m*b, "extension-growth")
        check(d*m*m == w*w, "tail-decay")
    return 64


def iota(a):
    return (a[0], a[1], 0)  # M18


def summand(a):
    return (0, 0, a)  # M19


def r_singular(a):
    return a[2]  # M20


def atomic(a):
    return a[:2]  # M21


def presentation():
    i = ((1, 0), (1, 1), (0, 1))
    p = ((1, -1, 1),)
    v = ((2, 4, -1), (3, -1, 5))
    h = mul(v, i)
    check(h == ((6, 3), (2, 4)), "restriction")
    check(mul(p, i) == ((0, 0),), "exact")
    check(trans(h) == mul(trans(i), trans(v)), "transpose-restriction")
    alt = plus(v, mul(((2,), (-3,)), p))
    check(alt == ((4, 2, 1), (0, 2, 2)), "correction-sign")
    check(mul(alt, i) == h and alt != v, "two-lifts")
    for a, b, c in itertools.product(range(-3, 4), repeat=3):
        x = iota((a, b))
        y = summand(c)
        z = tuple(j+k for j, k in zip(x, y))
        check(atomic(z) == (a, b) and r_singular(z) == c, "split-coefficients")
        check(r_singular(x) == 0 and atomic(y) == (0, 0), "annihilation")
        check(vec(v, (a, b, c)) == (2*a+4*b-c, 3*a-b+5*c), "pairing")
    return 343


def extend_tail(w, n):
    return w[:n] + (0,)*(len(w)-n)  # M22


def errseq(t, z):
    return tuple(normmax(tuple(a-b for a, b in zip(t, row))) for row in z)  # M23


def tail_seminorm(errors, n):
    return max(errors[n:])  # M24


def approx_rank(p, t):
    return tuple(x if i < p else 0 for i, x in enumerate(t))  # M25


def shell_add(a, b):
    return tuple(x-y for x, y in zip(a, b))  # M26


def lifting():
    for d in range(2, 9):
        for k in range(1, 20):
            w = tuple(i+2*k for i in range(d))
            z = tuple(extend_tail(w, n) for n in range(1, d+1))
            errors = errseq(w, z)
            check(errors == (w[-1],)*(d-1)+(0,), "quotient-tails")
            check(tail_seminorm(errors, d-1) == 0 and tail_seminorm(errors, 0) == w[-1], "tail-max")
            for n, row in enumerate(z, 1):
                check(approx_rank(n, w) == row, "coordinate-approximants")
            increments = [z[0]] + [shell_add(y, x) for x, y in zip(z, z[1:])]
            check(tuple(map(sum, zip(*increments))) == w, "compact-column-telescope")
    return 133


def vectors(row):
    return tuple(row[j+1]-row[j] for j in range(len(row)-1))  # M27


def coordinates(x, groups):
    return tuple(sum(x[j] for j in block) for block in groups)  # M28


def correction(x, groups, masses):
    return tuple(v-w for v, w in zip(masses, coordinates(x, groups)))  # M29


def disjoint():
    groups = ((0, 3, 6), (1, 4), (2, 5))
    for k in range(1, 33):
        a = tuple((j*j+k*j+1) % 7-3 for j in range(7))
        s = (k, 1-k, 2*k-4)
        actual = tuple(i+j for i, j in zip(coordinates(a, groups), s))
        check(correction(a, groups, actual) == s, "singular-extraction")
        check(coordinates(a, groups) == (a[0]+a[3]+a[6], a[1]+a[4], a[2]+a[5]), "partition")
        check(norm1(s) <= 2*(norm1(a)+norm1(s)), "retraction-bound")
        check(vectors(a) == tuple(a[i]-a[i-1] for i in range(1, 7)), "successive-differences")
    return 32


CHANGES = [
    ("x * y", "x + y"), ("zip(*a)", "zip(a[0])"), ("trans(b)", "b"),
    ("x + y", "x - y"), ("dot(row, x)", "-dot(row, x)"), ("sum(abs", "max(abs"),
    ("max(abs", "min(abs"), ("(-1, 1)", "(0, 1)"), ("x*x + y*y", "x*x - y*y"),
    ("x*x - y*y", "x*x + y*y"), ("2*x*y", "x*y"), ("t*t", "t"),
    ("- 2*diag", "- diag"), ("dot(s, u)", "-dot(s, u)"), ("m**4", "m**3"),
    ("m**3", "m**2"), ("(d, w)", "(w, d)"), ("a[1], 0", "a[1], 1"),
    ("(0, 0, a)", "(a, 0, 0)"), ("a[2]", "a[1]"), ("a[:2]", "a[1:]"),
    ("w[:n]", "w[:n-1]"), ("a-b", "a+b"), ("max(errors[n:])", "max(errors)"),
    ("i < p", "i <= p"), ("x-y", "x+y"), ("row[j+1]-row[j]", "row[j]-row[j+1]"),
    ("sum(x[j]", "sum(-x[j]"), ("v-w", "v+w"),
]


def mutate():
    src = Path(__file__).read_bytes()
    lines = src.decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory() as td:
        for n, (old, new) in enumerate(CHANGES, 1):
            tag = "  # M%02d\n" % n
            ids = [k for k, line in enumerate(lines) if line.endswith(tag)]
            check(len(ids) == 1, "mutation-site")
            k = ids[0]
            check(lines[k].count(old) == 1, "mutation-source")
            changed = list(lines)
            changed[k] = changed[k].replace(old, new)
            name = os.path.join(td, "variant_%02d.py" % n)
            raw = "".join(changed).encode("ascii")
            ast.parse(raw)
            with open(name, "wb") as stream:
                stream.write(raw)
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            p = subprocess.run(cmd + [name], stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
            check(p.returncode == 1 and p.stdout.startswith(b"REJECT ") and not p.stderr, "survivor-%02d" % n)
    return len(CHANGES)


def main():
    args = sys.argv[1:]
    check(args in ([], ["--mutate"]), "usage")
    counts = (presentation(), disjoint(), lifting(), local_bounds(), cube_checks())
    print("PASS pairing=%d masses=%d coordinate=%d growth=%d complex-moments=%d" % counts)
    if args:
        print("PASS physical one-line variants rejected=%d" % mutate())


if __name__ == "__main__":
    try:
        main()
    except Failed as exc:
        print("REJECT " + str(exc))
        sys.exit(1)
