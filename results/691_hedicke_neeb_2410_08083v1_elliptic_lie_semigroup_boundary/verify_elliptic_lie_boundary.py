"""Finite rational and integral checks; no test of a topological theorem is claimed."""

import ast
from fractions import Fraction as F
from itertools import combinations, permutations
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def need(ok, name):
    if not ok:
        raise Mismatch(name)


def cols(a):
    return list(zip(*a))


def mm(a, b):
    return [[sum(x * y for x, y in zip(r, c)) for c in cols(b)] for r in a]


def sub(a, b):
    return [[x - y for x, y in zip(r, s)] for r, s in zip(a, b)]


def diag(*xs):
    return [[x if i == j else 0 for j in range(len(xs))] for i, x in enumerate(xs)]


def block(a, b):
    return [list(r) + [0] * len(b) for r in a] + [[0] * len(a) + list(r) for r in b]


def scale(k, a):
    return [[k * x for x in r] for r in a]


def det(a):
    n = len(a)
    out = 0
    for p in permutations(range(n)):
        inv = sum(p[i] > p[j] for i, j in combinations(range(n), 2))
        prod = (-1) ** inv
        for i, j in enumerate(p):
            prod *= a[i][j]
        out += prod
    return out


def ranks(a):
    nr, nc = len(a), len(a[0])
    for k in range(min(nr, nc), 0, -1):
        for rs in combinations(range(nr), k):
            for cs in combinations(range(nc), k):
                if det([[a[i][j] for j in cs] for i in rs]):
                    return k
    return 0


def minors(a):
    out = []
    for k in range(1, 1 + len(a)):
        for ids in combinations(range(len(a)), k):
            out.append(det([[a[i][j] for j in ids] for i in ids]))
    return out


def lifted(p, q):
    # Quarter-turns on two U(1) factors; lifted determinant remembers the sum.
    return (p % 4, q % 4, p + q)


def add(v, w):
    return (v[0] + w[0], v[1] + w[1])


def same(v, w):
    return lifted(*v) == lifted(*w)


def fixed_sl2(a):
    basis = [[[1, 0], [0, -1]], [[0, 1], [0, 0]], [[0, 0], [1, 0]]]
    rs = []
    for b in basis:
        c = sub(mm(a, b), mm(b, a))
        rs.append([x for row in c for x in row])
    return 3 - ranks(rs)


def algebra():
    eye = diag(1, 1)
    zero = diag(0, 0)
    j = [[0, -1], [1, 0]]
    need(mm(j, j) == diag(-1, -1), "quarter-turn")
    form = block(scale(-1, j), scale(-1, j))
    x = block(j, zero)
    y = block(zero, j)
    c = block(j, j)
    for gen, rk in [(x, 2), (y, 2), (c, 4)]:
        q = mm(form, gen)
        need(q == [list(r) for r in cols(q)], "hamiltonian")
        need(min(minors(q)) >= 0 and ranks(q) == rk, "cone")
    need(det(mm(form, c)) == 1 and det(mm(form, x)) == 0, "definiteness")
    half = block(diag(-1, -1), eye)
    other = block(eye, diag(-1, -1))
    swap = [[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]]
    need(mm(mm(cols(swap), form), swap) == form, "swap symplectic")
    need(mm(mm(swap, half), swap) == other, "swap conjugacy")
    need(mm(half, other) == diag(-1, -1, -1, -1), "central complement")
    fixed_x = block(zero, diag(1, -1))
    fixed_e = block(zero, [[0, 1], [0, 0]])
    need(mm(half, fixed_x) == mm(fixed_x, half), "centralizer")
    need(sub(mm(fixed_x, fixed_e), mm(fixed_e, fixed_x)) == scale(2, fixed_e), "noncompact weight")
    need(fixed_sl2(diag(1, 1)) == 3, "central")
    for a in [j, diag(-2, F(-1, 2)), [[1, 1], [0, 1]], [[-1, 1], [0, -1]]]:
        need(det(a) == 1 and fixed_sl2(a) == 1, "sl2 fixed dimension")
    for m in range(1, 33):
        h = diag(m, F(1, m))
        hi = diag(F(1, m), m)
        b = mm(mm(h, j), hi)
        need(b == [[0, -m ** 2], [F(1, m ** 2), 0]], "escaping quarter-turn")
        need(mm(b, b) == diag(-1, -1), "interval factor")
        need(mm(mm(cols(b), scale(-1, j)), b) == scale(-1, j), "symplectic sequence")
    checks = 0
    for p, q, r, s in ((a, b, c0, d) for a in range(-5, 6) for b in range(-5, 6)
                        for c0 in range(-5, 6) for d in range(-5, 6)):
        ideal = q - s == -(p - r) and not (p - r) % 4
        need(same((p, q), (r, s)) == ideal, "cover lattice")
        checks += 1
    h1, h2 = (2, 0), (0, 2)
    need(add(h1, h2) == (2, 2), "half angle")
    need(same((8, 0), (4, 4)) and not same((4, 0), (0, 0)), "distinguish deck levels")
    need(same((4, 0), (0, 4)), "block swap on loops")
    return checks


# Independent changes to active model code, not changes to expected answers.
EDITS = [
    ("sum(x * y for", "sum(x + y for"),
    ("return [[x - y for", "return [[x + y for"),
    ("k * x for x in r", "k + x for x in r"),
    ("prod = (-1) ** inv", "prod = 1"),
    ("for k in range(min(nr, nc),", "for k in range(min(nr, nc) - 1,"),
    ("return (p % 4, q % 4, p + q)", "return (p % 4, q % 4, 0)"),
    ("return (p % 4, q % 4, p + q)", "return (p % 2, q % 2, p + q)"),
    ("return (p % 4, q % 4, p + q)", "return (p % 4, q % 4, p - q)"),
    ("return (v[0] + w[0],", "return (v[0] - w[1],"),
    ("c = sub(mm(a, b), mm(b, a))", "c = sub(mm(a, b), mm(a, b))"),
    ("return 3 - ranks(rs)", "return 2 - ranks(rs)"),
    ("j = [[0, -1], [1, 0]]", "j = [[0, 1], [1, 0]]"),
    ("form = block(scale(-1, j), scale(-1, j))", "form = block(j, scale(-1, j))"),
    ("x = block(j, zero)", "x = block(j, j)"),
    ("c = block(j, j)", "c = block(j, zero)"),
    ("half = block(diag(-1, -1), eye)", "half = block(diag(-1, 1), eye)"),
    ("fixed_x = block(zero, diag(1, -1))", "fixed_x = block(zero, diag(-1, 1))"),
    ("h = diag(m, F(1, m))", "h = diag(1, F(1, m))"),
    ("hi = diag(F(1, m), m)", "hi = diag(m, F(1, m))"),
    ("h1, h2 = (2, 0), (0, 2)", "h1, h2 = (4, 0), (0, 4)"),
]


def flags():
    f = sys.flags
    return (f.dont_write_bytecode, f.no_site, f.optimize)


def mutate():
    raw = Path(__file__).read_text(encoding="ascii")
    base, rest = raw.split("# Independent changes", 1)
    b, s, o = flags()
    opts = (["-B"] if b else []) + (["-S"] if s else []) + (["-" + "O" * o] if o else [])
    env = os.environ.copy()
    env["CHECK_MODE"] = repr(flags())
    env["PYTHONDONTWRITEBYTECODE"] = "1" if b else ""
    env.pop("PYTHONOPTIMIZE", None)
    with tempfile.TemporaryDirectory() as tmp:
        for ix, (before, after) in enumerate(EDITS):
            need(base.count(before) == 1, "edit anchor")
            fp = Path(tmp, "v%d.py" % ix)
            fp.write_bytes((base.replace(before, after) + "# Independent changes" + rest).encode("ascii"))
            cp = subprocess.run([sys.executable] + opts + [str(fp), "--child"], env=env, capture_output=True)
            need(cp.returncode == 19 and cp.stdout.startswith(b"MISMATCH:") and not cp.stderr, "kill %d" % ix)
    print("physical mathematical mutants killed: %d/%d" % (len(EDITS), len(EDITS)))


def main():
    argv = sys.argv[1:]
    if argv == ["--child"]:
        if os.environ.get("CHECK_MODE") != repr(flags()):
            sys.exit(21)
        try:
            algebra()
        except Mismatch as exc:
            print("MISMATCH:" + str(exc))
            sys.exit(19)
        return
    if argv == ["--mutate"]:
        mutate()
        return
    if argv not in ([], ["--selftest"]):
        sys.exit("usage: [--selftest|--mutate]")
    raw = Path(__file__).read_bytes()
    need(b"\r" not in raw and raw.isascii() and not raw.startswith(b"#!"), "source format")
    need(max(map(len, raw.splitlines())) <= 115, "line width")
    tree = ast.parse(raw)
    need(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "operation gate")
    print("algebra checks: PASS; squeezes: 32; exact torus lift comparisons: %d" % algebra())


if __name__ == "__main__":
    main()
