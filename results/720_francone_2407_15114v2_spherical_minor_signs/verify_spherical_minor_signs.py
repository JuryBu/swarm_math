"""Exact spherical-minor tests in minuscule weight bases. No external input."""
import hashlib
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(condition, reason):
    if not condition:
        raise ValueError(reason)


def matrix(f, n):
    edges = [(i, i + 1) for i in range(1, n)]
    if f == "E":
        edges = [(1, 3), (3, 4), (2, 4), (4, 5), (5, 6)]
    if f == "D":
        edges = [(i, i + 1) for i in range(1, n - 1)] + [(n - 2, n)]
    a = [[2 * int(i == j) for j in range(n)] for i in range(n)]
    for i, j in edges:
        a[i - 1][j - 1] = a[j - 1][i - 1] = -1
    if f == "B":
        a[-2][-1] = -2
    return a


def reflect(a, x, i):
    return tuple(t - x[i - 1] * u for t, u in zip(x, a[i - 1]))


def walk(a, word, x):
    s = 1
    for i in reversed(word):
        if x[i - 1] < 0:
            s = -s
        x = reflect(a, x, i)
    return x, s


def reduce(a, word):
    reg = (1,) * len(a)
    x = walk(a, word, reg)[0]
    letters = []
    while min(x) < 0:
        i = next(i for i, t in enumerate(x, 1) if t < 0)
        letters.append(i)
        x = reflect(a, x, i)
        need(len(letters) <= 120, "non-finite chamber reduction")
    need(x == reg, "regular chamber")
    return tuple(letters)


def permword(perm):
    p = list(perm)
    out = []
    while p != sorted(p):
        i = next(i for i in range(len(p) - 1) if p[i] > p[i + 1])
        p[i], p[i + 1] = p[i + 1], p[i]
        out.append(i + 1)
    return tuple(reversed(out))


def data(f, n, b):
    if f == "A":
        half = (n + 1) // 2
        j = n + 1 - b
        perm = tuple(t for i in range(1, half + 1) for t in (i, n + 2 - i))
        y = permword(perm)
        v = (j, j + 1, j - 1, j)
        us = [(), (j,), (j + 1, j)]
        fold = [(i, n + 1 - i) for i in range(1, half)] + [(half,)]
        return y, v, us, fold, j
    if f == "D":
        y = tuple(range(n - 1, 0, -1))
        v = tuple(range(1, n - 1)) + (n - 1, n) + tuple(range(n - 2, 0, -1))
        us = [tuple(range(i, 0, -1)) for i in range(n)]
        fold = [(i,) for i in range(1, n - 1)] + [(n - 1, n)]
        return y, v, us, fold, 1
    if f == "B":
        return (3, 2, 3), (3, 2, 3, 1, 2, 3), [(), (3,), (2, 3), (3, 2, 3)], [(1, 3), (2,)], 3
    y = (1, 5, 3, 4, 2, 3, 4, 5, 4, 3, 1, 6)
    v = (1, 3, 4, 2, 5, 4, 3, 1)
    us = [(), (1,), (3, 1), (4, 3, 1), (2, 4, 3, 1)]
    if b == 1:
        swap = (0, 6, 2, 5, 4, 3, 1)
        v = tuple(swap[i] for i in v)
        us = [tuple(swap[i] for i in w) for w in us]
    return y, v, us, [(1, 6), (3, 5), (2,), (4,)], 7 - b


def orbit(a, h):
    seen = {h}
    todo = [h]
    while todo:
        x = todo.pop()
        need(all(abs(t) <= 1 for t in x), "not minuscule")
        for i in range(1, len(a) + 1):
            t = reflect(a, x, i)
            if t not in seen:
                seen.add(t)
                todo.append(t)
    return sorted(seen)


def invariant(a, weights, fold, base):
    supported = {x for x in weights if all(sum(x[i - 1] for i in ids) == 0 for ids in fold)}
    eq = []
    for x in weights:
        for ids in fold:
            for d in (1, -1):
                targets = [reflect(a, x, i) for i in ids if x[i - 1] == d]
                terms = [z for z in targets if z in supported]
                if terms:
                    need(len(terms) == 2, "folded fixed-vector equation")
                    eq.append(terms)
    coeff = {base: 1}
    for _ in range(len(supported)):
        for x, z in eq:
            if x in coeff:
                coeff[z] = -coeff[x]
            if z in coeff:
                coeff[x] = -coeff[z]
    need(set(coeff) == supported, "invariant support connectivity")
    need(coeff[base] == 1 and all(coeff[x] + coeff[z] == 0 for x, z in eq), "fixed functional")
    return coeff


def propagate(a, coeff, moves, weights):
    val = dict(coeff)
    for i, d, t in moves:
        val = {x: val.get(x, 0) + (t * val.get(reflect(a, x, i), 0) if x[i - 1] == d else 0)
               for x in weights}
    return val


def moves(n, seed):
    if not seed:
        return []
    h = seed
    out = []
    for k in range(18 * n):
        h = (48271 * h) % 2147483647
        i = 1 + h % n
        d = (-1, 1)[(h >> 9) % 2]
        t = (-2, -1, 1, 2)[(h >> 17) % 4]
        out.append((i, d, t))
    return out


def minor_descriptor(a, y, t, h):
    weight, sign = walk(a, reduce(a, t), h)
    point, second = walk(a, y, weight)
    return point, sign * second


def diag():
    for a, b in itertools.product(range(-4, 5), repeat=2):
        m = ((1 + a * b, a), (b, 1))
        need(m[0][0] * m[1][1] - m[1][0] * m[0][1] == 1, "diagonal determinant")
    return 81


def excluded():
    # B2/D2 has equal ranks. A common-torus fixed Borel contains exactly two positive D2 roots.
    roots = [(a, b) for a, b in itertools.product((-1, 1), repeat=2)]
    axes = [(i, 0) for i in (-1, 1)] + [(0, i) for i in (-1, 1)]
    chambers = [(a, b) for a in (-2, -1, 1, 2) for b in (-2, -1, 1, 2) if abs(a) != abs(b)]
    for x, y in chambers:
        large = sum(x * a + y * b > 0 for a, b in roots + axes)
        small = sum(x * a + y * b > 0 for a, b in roots)
        need((large, small) == (4, 2), "B2/D2 cannot be minimal rank")
    return len(chambers)


def sign_at(f, n, b):
    return {"A": -1, "B": 1, "D": (-1) ** n, "E": 1 if b == 6 else -1}[f]


def cases(f, n, bs):
    a = matrix(f, n)
    models = {}
    for b in bs:
        y, v, us, fold, j = data(f, n, b)
        h = tuple(int(i == j) for i in range(1, n + 1))
        weights = orbit(a, h)
        base = walk(a, y, h)[0]
        c = invariant(a, weights, fold, base)
        hatted = reduce(a, y + v + y[::-1])
        ra, s = walk(a, hatted, base)
        rb, t = minor_descriptor(a, y, v, h)
        need(ra == rb and s * t == sign_at(f, n, b), "two-lift sign")
        need(c.get(rb, 0) * t == sign_at(f, n, b), "independent invariant sign")
        pairs = []
        for u in us:
            x = minor_descriptor(a, y, u, h)
            z = minor_descriptor(a, y, u + v, h)
            pairs.append(((-1) ** len(reduce(a, u)), x, z))
        models[b] = weights, c, base, pairs
    digest = hashlib.sha256()
    for seed in (0, 11, 29, 43, 71):
        moved = {b: propagate(a, c, moves(n, seed), w) for b, (w, c, _, _) in models.items()}
        for b, (_, _, base, pairs) in models.items():
            val = moved[b]
            terms = [p * s * t * val.get(x, 0) * val.get(z, 0) for p, (x, s), (z, t) in pairs]
            target = sign_at(f, n, b)
            for b2, (_, _, base2, _) in models.items():
                if (f == "A" and abs(b - b2) == 2) or (f == "E" and b != b2):
                    target *= moved[b2].get(base2, 0)
            need(sum(terms) == target, "full quadratic identity")
            if seed == 0:
                need(terms[1:] == [0] * (len(terms) - 1), "other summands at identity")
            digest.update((str((seed, b, terms, target)) + "\n").encode("ascii"))
    return digest.hexdigest()[:16]


def run():
    print("diagonal SL2 matrices:", diag(), "; excluded SO5/SO4 chambers:", excluded())
    for f, n, bs in [("A", 3, [2]), ("A", 5, [2, 4]), ("A", 7, [2, 4, 6]), ("D", 3, [1]),
                     ("D", 4, [1]), ("D", 5, [1]), ("B", 3, [3]), ("E", 6, [1, 6])]:
        key = (f, n)
        golden = {("A", 3): "cfff5d0b76bd052e", ("A", 5): "840ab5f8d84e11cc", ("A", 7): "f2db547a71367e13",
                  ("D", 3): "7d68c2be80e84f96", ("D", 4): "a23d24fea5b2902b", ("D", 5): "b0edbe5b9519f1d0",
                  ("B", 3): "196f5621749cc3f4", ("E", 6): "1659a5072b840966"}
        measured = cases(f, n, bs)
        need(measured == golden[key], "integer evaluations disagree")
        print(f, n, bs, [sign_at(f, n, b) for b in bs], measured)


def mutants():
    changes = [
        ("(2, 4), (4, 5)", "(2, 3), (4, 5)"),
        ("[(n - 2, n)]", "[(n - 1, n)]"),
        ("a[-2][-1] = -2", "a[-2][-1] = -1"),
        ("t - x[i - 1] * u", "t + x[i - 1] * u"),
        ("if x[i - 1] < 0:", "if x[i - 1] > 0:"),
        ("for i in reversed(word):", "for i in word:"),
        ("return tuple(reversed(out))", "return tuple(out)"),
        ("j = n + 1 - b", "j = n - b"),
        ("(i, n + 2 - i)", "(i, i + half)"),
        ("(j, j + 1, j - 1, j)", "(j, j + 1, j - 1, j + 1)"),
        ("[(), (j,), (j + 1, j)]", "[(), (j,), (j - 1, j - 1)]"),
        ("(n - 1, n) + tuple", "(n - 1, n - 1) + tuple"),
        ("tuple(range(i, 0, -1))", "tuple(range(i, 1, -1))"),
        ("(3, 2, 3, 1, 2, 3)", "(3, 2, 3, 1, 3, 2)"),
        ("(1, 5, 3, 4, 2, 3", "(1, 3, 5, 4, 2, 4"),
        ("(1, 3, 4, 2, 5, 4, 3, 1)", "(3, 1, 4, 2, 5, 4, 3, 1)"),
        ("(2, 4, 3, 1)]", "(2, 4, 3, 3)]"),
        ("(0, 6, 2, 5, 4, 3, 1)", "(0, 6, 2, 3, 4, 5, 1)"),
        ("(4,)], 7 - b", "(4,)], b"),
        ("coeff[z] = -coeff[x]", "coeff[z] = coeff[x]"),
        ("coeff[x] = -coeff[z]", "coeff[x] = coeff[z]"),
        ("sum(x[i - 1] for i in ids) == 0", "sum(x[i - 1] for i in ids) >= 0"),
        ("(t * val.get(reflect", "(2 * t * val.get(reflect"),
        ("sign * second", "sign"),
        ('"A": -1, "B": 1', '"A": 1, "B": 1'),
        ('"D": (-1) ** n', '"D": (-1) ** (n + 1)'),
        ('"E": 1 if b == 6', '"E": -1 if b == 6'),
        ("minor_descriptor(a, y, u + v, h)", "minor_descriptor(a, y, v + u, h)"),
        ("(-1) ** len(reduce(a, u))", "1 ** len(reduce(a, u))"),
        ("abs(b - b2) == 2", "abs(b - b2) == 1"),
        ("f == \"E\" and b != b2", "f == \"E\" and b == b2"),
        ("1 + a * b, a", "1 - a * b, a"),
        ("roots + axes)", "roots + roots + axes)"),
    ]
    source = Path(__file__).read_bytes().decode("ascii")
    body, tail = source.split("def mutants():", 1)
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    env = dict(os.environ)
    env["MINOR_CHILD"] = repr((sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
    with tempfile.TemporaryDirectory(prefix="spherical-minors-") as tmp:
        for idx, (old, new) in enumerate(changes):
            need(body.count(old) == 1, "mutation anchor: " + old)
            revised = body.replace(old, new) + "def mutants():" + tail
            p = Path(tmp, "case_" + str(idx) + ".py")
            p.write_bytes(revised.encode("ascii"))
            r = subprocess.run([sys.executable] + flags + [str(p)], env=env, capture_output=True, timeout=30)
            need(r.returncode == 3 and r.stderr.startswith(b"math rejection:"), "surviving or invalid: " + old)
    print("physical mathematical mutants rejected:", len(changes))


if __name__ == "__main__":
    child = os.environ.get("MINOR_CHILD")
    if child is not None:
        need(child == repr((sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)), "child flags")
    try:
        run()
    except ValueError as exc:
        if not child:
            raise
        print("math rejection:", exc, file=sys.stderr)
        sys.exit(3)
    if sys.argv[1:] == ["--mutate"]:
        mutants()
    else:
        need(len(sys.argv) == 1, "unknown argument")
