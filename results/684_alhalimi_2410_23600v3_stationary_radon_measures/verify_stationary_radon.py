import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path


def insist(test):
    if not test:
        raise ArithmeticError("mathematical mismatch")


def mul(a, b):
    return tuple(a[i] for i in b)


def inv(a):
    return tuple(a.index(i) for i in range(len(a)))


def fibers(u, a, v):
    return {mul(mul(l, a), r) for l in u for r in v}


def left_diff(u):
    return {mul(inv(j), i) for i in u for j in u if i != j}


def right_diff(v):
    return {mul(i, inv(j)) for i in v for j in v if i != j}


def allowed(a, d, c):
    return not any(mul(mul(inv(a), t), a) in c for t in d)


def neighbors(u, a, v):
    return {mul(mul(l, a), r) for l in left_diff(u) | {a0(a)} for r in right_diff(v) | {a0(a)}} - {a}


def a0(a):
    return tuple(range(len(a)))


def words(p, q):
    w = list(p)
    for t in q:
        if w and w[-1] == -t:
            w.pop()
        else:
            w.append(t)
    return tuple(w)


def reverse(w):
    return tuple(-i for i in reversed(w))


def conjugate(t, d):
    return words(words(reverse(t), d), t)


def ll_constants(delta):
    size = 8 * delta
    prob = Fraction(1, size * size)
    dep = 2 * size * delta
    z = Fraction(1, 4 * size * delta)
    lower = z * (1 - dep * z)
    return size, prob, dep, z, lower


def edgeprob(left, right, edges):
    hits = sum((x, y) in edges for x in left for y in right)
    return Fraction(hits, len(left) * len(right))


def crossbounds(candidates, edges):
    return [sum(a in side or b in side for a, b in edges) for side in candidates]


def mass(g):
    return Fraction(2) ** g


def step(g):
    return 2 * mass(g - 1) + mass(g + 1)


def shift_cover(k, centers, modulus):
    return {(f + s) % modulus for s in centers for f in k}


def blocked(target, l, r):
    return mul(mul(inv(l), target), inv(r))


def newlayer(a, b):
    return {mul(x, y) for x in a for y in b}


def check_group():
    group = list(itertools.permutations(range(3)))
    unit = group[0]
    for a, b in itertools.product(group, repeat=2):
        p = mul(a, b)
        insist(all(p[i] == a[b[i]] for i in range(3)))
        insist(all(inv(a)[a[i]] == i for i in range(3)))
    for u1, u2, v1, v2 in itertools.product(group, repeat=4):
        u = {unit, u1, u2}
        v = {unit, v1, v2}
        d, c = left_diff(u), right_diff(v)
        for a in group:
            tab = {tuple(i[a[j[k]]] for k in range(3)) for i in u for j in v}
            insist(fibers(u, a, v) == tab)
            good = len(tab) == len(u) * len(v)
            insist(allowed(a, d, c) == good)
            hits = {b for b in group if b != a and tab.intersection(fibers(u, b, v))}
            insist(neighbors(u, a, v) == hits)
    for l, r, b in itertools.product(group, repeat=3):
        insist(mul(mul(l, blocked(b, l, r)), r) == b)
    for a, b in itertools.product(group, repeat=2):
        insist(newlayer({unit, a}, {unit, b}) == {unit, a, b, mul(a, b)})


def check_free():
    letters = (-2, -1, 1, 2)
    sample = [()]
    for n in range(1, 4):
        sample += [p for p in itertools.product(letters, repeat=n) if all(i != -j for i, j in zip(p, p[1:]))]
    for d in sample:
        insist(words(d, reverse(d)) == ())
        insist(reverse(reverse(d)) == d)
    for m in range(2, 9):
        p = [(2,) * j for j in range(1, m + 1)]
        for d in ((1,), (-1,), (1, 1)):
            con = {conjugate(t, d) for t in p}
            oracle = {(-2,) * j + d + (2,) * j for j in range(1, m + 1)}
            insist(con == oracle)
            forbidden = set(sorted(con)[::2])
            for x in sample:
                for t in p:
                    eq = conjugate(words(t, x), d) in forbidden
                    rhs = conjugate(t, d) in {conjugate(reverse(x), w) for w in forbidden}
                    insist(eq == rhs)
                bad = sum(conjugate(words(t, x), d) in forbidden for t in p)
                insist(bad <= len(forbidden))


def check_transversal():
    for delta in range(1, 12):
        size, prob, dep, z, lower = ll_constants(delta)
        insist(size == 8 * delta and prob * size ** 2 == 1)
        insist(dep == 2 * size * delta and z * 4 * size * delta == 1)
        insist(lower == Fraction(1, 8 * size * delta))
        insist(z * (1 - z) ** dep >= lower >= prob)
    modulus = 37
    width = 4
    pieces = []
    for x in range(modulus):
        candidate = {(x + i) % modulus for i in range(width)}
        if all(candidate.isdisjoint(p) for p in pieces):
            pieces.append(candidate)
    centers = [min(p) for p in pieces]
    edges = {(a, b) for i, p in enumerate(pieces) for q in pieces[i + 1:] for a in p for b in q
             if (b - a) % modulus in (1, modulus - 1)}
    for i, p in enumerate(pieces):
        for q in pieces[i + 1:]:
            expected = sum(Fraction(1, width ** 2) for a, b in edges if a in p and b in q)
            insist(edgeprob(p, q, edges) == expected)
    insist(crossbounds(pieces, edges) == [1, 2, 2, 2, 2, 2, 2, 2, 1])
    insist(not any(a in centers and b in centers for a, b in edges))
    block = range(width)
    multiplier = {b - a - c for a, b, c in itertools.product(block, repeat=3)}
    insist(shift_cover(multiplier, centers, modulus) == set(range(modulus)))
    insist(shift_cover({-1}, [3], modulus) == {2})


def check_mass():
    for g in range(-8, 8):
        insist(mass(g + 1) == 2 * mass(g) and mass(0) == 1)
        insist(step(g) == 3 * mass(g))
    sizes = [1, 3, 9, 27]
    b = {0}
    for k in sizes:
        layers = [set(x + y for y in b) for x in (-k, 0, k)]
        insist(sum(map(len, layers)) == len(set.union(*layers)))
        insist(sum(mass(x) for x in (-k, k)) > 1)
        b = set.union(*layers)
    insist(b == set(range(-40, 41)))
    for c in (2, 3, 5):
        sample = list(itertools.product(range(3), repeat=c))
        for w in sample:
            residual = [2 * w[i] - w[(i - 1) % c] - w[(i + 1) % c] for i in range(c)]
            insist(sum(residual) == 0)
            if min(residual) >= 0:
                insist(len(set(w)) == 1)


def exercise():
    check_group()
    check_free()
    check_transversal()
    check_mass()


EDITS = (
    ("tuple(a[i] for i in b)", "tuple(b[i] for i in a)"),
    ("tuple(a.index(i) for i", "tuple(a[i] for i"),
    ("mul(mul(l, a), r) for l in u", "mul(mul(r, a), l) for l in u"),
    ("mul(inv(j), i) for i in u", "mul(i, inv(j)) for i in u"),
    ("mul(i, inv(j)) for i in v", "mul(inv(j), i) for i in v"),
    ("mul(mul(inv(a), t), a) in c", "mul(mul(a, t), inv(a)) in c"),
    ("for r in right_diff(v) | {a0(a)}} - {a}", "for r in right_diff(v) | {a0(a)}}"),
    ("w[-1] == -t", "w[-1] == t"),
    ("tuple(-i for i in reversed(w))", "tuple(-i for i in w)"),
    ("words(words(reverse(t), d), t)", "words(words(t, d), reverse(t))"),
    ("size = 8 * delta", "size = 7 * delta"),
    ("Fraction(1, size * size)", "Fraction(1, size)"),
    ("dep = 2 * size * delta", "dep = size * delta"),
    ("z = Fraction(1, 4 * size * delta)", "z = Fraction(1, 2 * size * delta)"),
    ("lower = z * (1 - dep * z)", "lower = z * (1 + dep * z)"),
    ("sum((x, y) in edges for", "sum((y, x) in edges for"),
    ("Fraction(hits, len(left) * len(right))", "Fraction(hits, len(left) + len(right))"),
    ("sum(a in side or b in side", "sum(a in side and b in side"),
    ("Fraction(2) ** g", "Fraction(3) ** g"),
    ("2 * mass(g - 1) + mass(g + 1)", "mass(g - 1) + 2 * mass(g + 1)"),
    ("(f + s) % modulus", "(s - f) % modulus"),
    ("mul(mul(inv(l), target), inv(r))", "mul(mul(inv(r), target), inv(l))"),
    ("mul(x, y) for x in a for y in b", "mul(y, x) for x in a for y in b"),
    ("(x + i) % modulus for i in range(width)", "(x + 2 * i) % modulus for i in range(width)"),
)


def mutate():
    source = Path(__file__).read_bytes()
    body, tail = source.split(b"\nEDITS = (", 1)
    opts = ["-B"] if sys.dont_write_bytecode else []
    if sys.flags.no_site:
        opts += ["-S"]
    if sys.flags.optimize:
        opts += ["-" + "O" * sys.flags.optimize]
    flags = (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
    env = dict(os.environ, EXPECT_FLAGS=",".join(map(str, flags)))
    with tempfile.TemporaryDirectory() as root:
        for i, (old, new) in enumerate(EDITS):
            a, b = old.encode(), new.encode()
            if body.count(a) != 1 or b"\n" in a + b:
                raise ValueError(old)
            rewritten = body.replace(a, b, 1) + b"\nEDITS = (" + tail
            if sum(x != y for x, y in zip(rewritten.splitlines(), source.splitlines())) != 1:
                raise ValueError("not a single-line substitution")
            filename = Path(root, "variant" + str(i) + ".py")
            filename.write_bytes(rewritten)
            cmd = [sys.executable] + opts + [str(filename), "--physical-child"]
            r = subprocess.run(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            if (r.returncode, r.stdout, r.stderr) != (3, b"mathematical mismatch\n", b""):
                raise RuntimeError((old, r.returncode, r.stdout, r.stderr))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--physical-child"]:
        flags = (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
        if ",".join(map(str, flags)) != os.environ.get("EXPECT_FLAGS"):
            raise RuntimeError("child mode mismatch")
        try:
            exercise()
        except ArithmeticError as e:
            if str(e) == "mathematical mismatch":
                print(str(e))
                return 3
            raise
    elif sys.argv[1:] == ["--mutate"]:
        exercise()
        mutate()
    elif not sys.argv[1:]:
        exercise()
    else:
        raise ValueError("unrecognized option")
    print("Finite group, conjugacy, transversal, and stationarity checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
