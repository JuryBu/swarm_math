"""Exact finite experiments for unit values of quadratic lattices. Python 3.9+, standard library."""
import ast
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


class Reject(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise Reject(label)


def add(v, w):
    return tuple(a + b for a, b in zip(v, w))  # M01


def scale(i, v):
    return tuple(i * x for x in v)  # M02


def cubmul(v, w, a):
    h = [0] * 5
    for i, x in enumerate(v):
        for j, y in enumerate(w):
            h[i + j] += x * y  # M03
    for k in (4, 3):
        h[k - 1] += a * h[k]  # M04
        h[k - 2] += (a + 3) * h[k]  # M05
        h[k - 3] += h[k]  # M06
    return tuple(h[:3])


def bimul(v, w):
    h = [0] * 4
    for i, x in enumerate(v):
        for j, y in enumerate(w):
            factor = (3 if i & j & 1 else 1) * (35 if i & j & 2 else 1)  # M07
            h[i ^ j] += x * y * factor  # M08
    return tuple(h)


def det3(u, v, w):
    aa = u[0] * (v[1] * w[2] - v[2] * w[1])  # M09
    bb = u[1] * (v[2] * w[0] - v[0] * w[2])  # M10
    cc = u[2] * (v[0] * w[1] - v[1] * w[0])  # M11
    return aa + bb + cc


@lru_cache(None)
def cnorm(x, a):
    y = cubmul(x, (0, 1, 0), a)
    z = cubmul(x, (0, 0, 1), a)
    return det3(x, y, z)


@lru_cache(None)
def bnorm(x):
    a, b, c, d = x
    p = a*a + 3*b*b - 35*(c*c + 3*d*d)  # M12
    q = 2*a*b - 70*c*d  # M13
    return p*p - 3*q*q  # M14


def squarefree(x):
    for p in range(2, math.isqrt(x) + 1):
        while x % (p*p) == 0:
            x //= p*p
    return x


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))  # M15


def reflect(v, u):
    c = Fraction(2*dot(v, u), dot(u, u))  # M16
    return tuple(x - c*y for x, y in zip(v, u))  # M17


def group_check():
    one = (1, 0)
    two = (1, 1)
    eye = ((1, 0), (0, 1))
    basis = (one, two)
    group = {eye}
    todo = [eye]
    while todo:
        m = todo.pop()
        for v in basis:
            k = tuple(reflect(col, v) for col in m)
            ck(dot(k[0], k[0]) == dot(k[1], k[1]) == 1 and dot(*k) == 0, "orthogonal columns")
            if k not in group:
                group.add(k)
                todo.append(k)
        ck(len(group) <= 8, "finite dihedral group")
    ck(len(group) == 8, "dihedral group order")
    orbits = []
    for v in basis:
        proj = set()
        for m in group:
            col = tuple(v[0]*i + v[1]*j for i, j in zip(*m))  # M18
            proj.add(min(col, tuple(-z for z in col)))
        orbits.append(proj)
    ck(list(map(len, orbits)) == [2, 2] and not orbits[0] & orbits[1], "reflecting lines")
    ck({dot(x, x) for x in orbits[0]} == {1} and {dot(x, x) for x in orbits[1]} == {2}, "lengths")
    return len(group), sum(map(len, orbits)), len(orbits)


def algebra_checks():
    ck(add((1, 2), (4, 5)) == (5, 7) and scale(-2, (1, 3)) == (-2, -6), "linear operations")
    for a in (-1, 0, 1):
        t = (0, 1, 0)
        ck(cubmul(t, t, a) == (0, 0, 1), "quadratic power")
        ck(cubmul((0, 0, 1), t, a) == (1, a + 3, a), "defining cubic")
        ck(cnorm(t, a) == 1 and cnorm((1, 1, 0), a) == -1, "two explicit cubic units")
        ck(cnorm((2, 0, 0), a) == 8, "degree three")
    u = (1, 0, 0, 0)
    r = (0, 1, 0, 0)
    t = (0, 0, 1, 0)
    b = (1, 1, 0, 0)
    e = (2, 1, 0, 0)
    f = (6, 0, 1, 0)
    ck(bimul(r, r) == scale(3, u) and bimul(t, t) == scale(35, u), "field generators")
    ck(bimul(r, t) == (0, 0, 0, 1), "compositum")
    ck(bimul(b, b) == scale(2, e), "first class identity")
    c = (5, 0, 1, 0)
    ck(bimul(c, c) == scale(10, f), "second class identity")
    ck(bimul(e, (2, -1, 0, 0)) == u and bimul(f, (6, 0, -1, 0)) == u, "unit inverses")
    ck(bnorm((1, 1, 1, 1)) == (1-3)**2 * (1-35)**2, "factorized norm")
    ck(bnorm((1, 2, 1, 1)) == 3061, "mixed norm")
    roots = {1, 3, 35, 105}  # rational square classes becoming squares in the field
    labels = (1, 2, 10, 5)
    for i, x in enumerate(labels):
        for y in labels[:i]:
            ck(squarefree(x*y) not in roots, "four inequivalent diagonal classes")
    ck(len({squarefree(x*y) for x in roots for y in roots}) == 4, "biquadratic subgroup")
    ck(det3((1, 2, 3), (3, 1, 4), (2, 3, 1)) == 20, "determinant expansion")
    return u, e, f, b


def sums_of_blocks(blocks):
    rows = [(None, 1)]
    for block in blocks:
        acc = {}
        for v, mult in rows:
            for w, count in block.items():
                z = w if v is None else add(v, w)
                acc[z] = acc.get(z, 0) + mult*count
        rows = list(acc.items())
    return rows


def field_search(tag, a, n, classical, data):
    bi = tag == "bi"
    if bi:
        one, eps, delta, cross = data
        fieldmul = bimul
        norm = bnorm
        alphabet = [one, (0, 1, 0, 0), (0, 0, 1, 0), eps, delta]
        labels = (one, eps, delta, bimul(eps, delta))
        diagonal = labels[:n]
    else:
        one = (1, 0, 0)
        fieldmul = lambda x, y: cubmul(x, y, a)
        norm = lambda x: cnorm(x, a)
        eps = delta = cross = one
        alphabet = [one, (0, 1, 0), (1, 1, 0), (0, 0, 1), (0, 1, 1)]
        labels = (one,)
        diagonal = (one,)*n
    zero = scale(0, one)
    alphabet = [zero] + alphabet + [scale(-1, x) for x in alphabet]
    sq = {x: fieldmul(x, x) for x in alphabet}
    blocks = []
    for j in range(0, n, 2):
        block = {}
        for x in alphabet:
            ys = alphabet if j+1 < n else [zero]
            for y in ys:
                val = fieldmul(diagonal[j], sq[x])
                if j+1 < n:
                    val = add(val, fieldmul(diagonal[j+1], sq[y]))  # M19
                    if not classical:
                        coeff = fieldmul(diagonal[j], cross)
                        val = add(val, fieldmul(coeff, fieldmul(x, y)))  # M20
                block[val] = block.get(val, 0) + 1
        blocks.append(block)
    rows = sums_of_blocks(blocks)
    count = sum(m for _, m in rows)
    ck(count == len(alphabet)**n, "box size")
    hits = [(v, m) for v, m in rows if norm(v) == 1]  # M21
    # Assign only by an explicit integral square multiplier. Search includes extra small units.
    more = [add(x, y) for x in alphabet for y in alphabet]
    roots = {x for x in alphabet + more if abs(norm(x)) == 1}
    roots.update(fieldmul(x, y) for x, y in itertools.product(tuple(roots), repeat=2))
    cert = {fieldmul(u, fieldmul(x, x)): j for j, u in enumerate(labels) for x in roots}
    observed = set()
    for v, _ in hits:
        ck(v in cert, "each observed unit has an explicit square-class certificate")
        observed.add(cert[v])
    ck(observed == set(range(n if bi else 1)), "attained classes")
    return count, sum(m for _, m in hits), len(hits), len(observed)



def intertwine(data):
    one, eps, _, b = data
    h = (-1, 1, 0, 0)
    ck(bimul(b, h) == scale(2, one) and bimul(h, eps) == b, "reciprocal root coefficient")

    def image(x, y):
        by = bimul(b, y)
        return add(scale(2, x), by), by  # M22

    def norm_of(x, y):
        return add(add(bimul(x, x), bimul(b, bimul(x, y))), bimul(eps, bimul(y, y)))  # M23

    alphabet = (one, eps, b, h, (0, 0, 1, 0), (0, 1, 1, -1), (0, 0, 0, 0))
    for x, y in itertools.product(alphabet, repeat=2):
        c, d = image(x, y)
        ck(add(bimul(c, c), bimul(d, d)) == scale(4, norm_of(x, y)), "sum of two squares identity")
        r = (scale(-1, add(x, bimul(b, y))), y)  # M24
        t = (x, scale(-1, add(y, bimul(h, x))))  # M25
        ck(image(*r) == (scale(-1, c), d), "short root equivariance")
        ck(image(*t) == (scale(-1, d), scale(-1, c)), "long root equivariance")
        ck(norm_of(*r) == norm_of(x, y) == norm_of(*t), "integral isometries")
    return len(alphabet)**2


def run():
    data = algebra_checks()
    pairs = intertwine(data)
    gc = group_check()
    rows = []
    for a in (-1, 0, 1, None):
        for cl in (True, False):
            for n in (2, 3, 4):
                tag = "bi" if a is None else "cub"
                rows.append(field_search(tag, a, n, cl, data))
    totals = tuple(map(sum, zip(*rows)))
    ck(len(rows) == 24, "parameter grid")
    ck(totals == EXPECTED, "exact scan signatures")
    print("B2 group order/line count/orbit count:", *gc, "; intertwining test inputs:", pairs)
    print("3 real cyclic cubics and Q(sqrt(3),sqrt(35)); each rank 2,3,4; diagonal or cross terms.")
    print("Per field then classical/nonclassical: rows=(vectors, unit hits, distinct unit values, classes).")
    for k in range(0, len(rows), 3):
        print(" ", k//6 + 1, "classical" if k % 6 == 0 else "nonclassical", *rows[k:k+3])
    print("Totals: boxes, vectors, unit hits, sum of value counts, sum of class counts:", len(rows), *totals)


EXPECTED = (128744, 768, 144, 36)


MUTS = {
    1: ("a + b", "a - b"),
    2: ("i * x", "i + x"),
    3: ("x * y", "x + y"),
    4: ("a * h[k]", "(a+1) * h[k]"),
    5: ("a + 3", "a + 2"),
    6: ("+= h[k]", "-= h[k]"),
    7: ("35 if", "33 if"),
    8: ("i ^ j", "i | j"),
    9: ("v[1] * w[2] -", "v[1] * w[2] +"),
    10: ("v[2] * w[0] -", "v[2] * w[0] +"),
    11: ("v[0] * w[1] -", "v[0] * w[1] +"),
    12: ("+ 3*b*b", "- 3*b*b"),
    13: ("70*c*d", "35*c*d"),
    14: ("3*q*q", "2*q*q"),
    15: ("x*y", "x+y"),
    16: ("2*dot", "3*dot"),
    17: ("x - c*y", "x + c*y"),
    18: ("v[0]*i + v[1]*j", "v[0]*j + v[1]*j"),
    19: ("diagonal[j+1]", "diagonal[j]"),
    20: ("add(val, fieldmul(coeff", "add(val, fieldmul(scale(2, coeff)"),
    21: ("norm(v) == 1", "norm(v) == -1"),
    22: ("scale(2, x)", "scale(1, x)"),
    23: ("bimul(b, bimul(x, y))", "bimul(eps, bimul(x, y))"),
    24: ("bimul(b, y)", "bimul(h, y)"),
    25: ("bimul(h, x)", "bimul(b, x)"),
}


def mutate():
    source = Path(__file__).read_bytes().decode("ascii")
    ck("\r" not in source and source.endswith("\n"), "LF")
    ck(max(map(len, source.splitlines())) <= 115, "width")
    flags = (["-B"] if sys.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    flags += ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, "case.py")
        for i, (old, new) in MUTS.items():
            lines = source.splitlines(True)
            ix, = (j for j, line in enumerate(lines) if line.rstrip().endswith("# M%02d" % i))
            ck(lines[ix].count(old) == 1, "unique edit")
            lines[ix] = lines[ix].replace(old, new)
            mutant = "".join(lines)
            ast.parse(mutant)
            path.write_bytes(mutant.encode("ascii"))
            mode = "%s:%s:%s" % (sys.flags.optimize, sys.flags.no_site, int(sys.dont_write_bytecode))
            proc = subprocess.run([sys.executable] + flags + [str(path), "--child", mode], capture_output=True)
            ck(proc.returncode == 3 and not proc.stderr and proc.stdout.startswith(b"REJECT "), "mutant %d" % i)
            print("M%02d" % i, proc.stdout.decode("ascii").strip())
    print("mathematical mutants rejected:", len(MUTS))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    if args[:1] == ["--child"]:
        mode = "%s:%s:%s" % (sys.flags.optimize, sys.flags.no_site, int(sys.dont_write_bytecode))
        if args != ["--child", mode]:
            return 4
    try:
        if args == ["--mutate"]:
            mutate()
        elif not args or args[0] == "--child":
            run()
        else:
            return 2
    except Reject as exc:
        print("REJECT", exc)
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
