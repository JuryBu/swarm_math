"""Exact certificate for a rational complex symplectic nilpotent Lie algebra."""
import ast
import itertools
import os
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

N = 12
# Entries are (output covector, first input, second input, CE coefficient); indices start at one.
CE = [
    (3, 1, 5, 2),
    (4, 2, 5, 2),
    (6, 1, 3, 2),
    (6, 2, 4, 2),
    (7, 5, 9, 2),
    (7, 4, 11, 1),
    (7, 3, 12, -1),
    (8, 5, 10, 2),
    (8, 3, 11, 1),
    (8, 4, 12, 1),
    (9, 1, 12, 1),
    (9, 2, 11, -1),
    (10, 1, 11, -1),
    (10, 2, 12, -1),
]
# J on vector columns (signed one-based output).
JCOL = (
    2, -1,
    4, -3,
    6, -5,
    8, -7,
    10, -9,
    12, -11,
)
# Real and imaginary parts of the complex two-form.
REAL = [
    (1, 7, 1),
    (2, 8, -1),
    (3, 9, 1),
    (4, 10, -1),
    (5, 11, 1),
    (6, 12, -1),
]
IMAG = [
    (1, 8, 1),
    (2, 7, 1),
    (3, 10, 1),
    (4, 9, 1),
    (5, 12, 1),
    (6, 11, 1),
]


def need(ok, name):
    if not ok:
        raise ValueError("failed: " + name)


def vec(*terms):
    out = {}
    for i, a in terms:
        out[i] = out.get(i, 0) + F(a)
    return {i: a for i, a in out.items() if a}


def combine(*pairs):
    return vec(*((i, a * c) for c, v in pairs for i, a in v.items()))


def linear(v, columns):
    return combine(*((a, columns[i]) for i, a in v.items()))


def rowbasis(rows):
    basis = {}
    for v in rows:
        v = dict(v)
        for i, b in sorted(basis.items()):
            if i in v:
                v = combine((1, v), (-v[i], b))
        if not v:
            continue
        p = min(v)
        w = combine((F(1, v[p]), v))
        for i, b in list(basis.items()):
            if p in b:
                basis[i] = combine((1, b), (-b[p], w))
        basis[p] = w
    return dict(sorted(basis.items()))


def kernel(rows):
    b = rowbasis(rows)
    return [vec((f, 1), *((i, -w.get(f, 0)) for i, w in b.items())) for f in range(N) if f not in b]


def sparse_remainder(v, reduced):
    for i, b in reduced.items():
        if i in v:
            v = combine((1, v), (-v[i], b))
    return v


def oriented(a, b):
    if set(a).intersection(b):
        return None, 0
    return tuple(sorted(a + b)), (-1) ** sum(x > y for x in a for y in b)


def wedge(f, g):
    total = {}
    for a, x in f.items():
        for b, y in g.items():
            c, s = oriented(a, b)
            if s:
                total[c] = total.get(c, 0) + s * x * y
    return {a: x for a, x in total.items() if x}


def differential(f, d):
    terms = []
    for a, v in f.items():
        for j, i in enumerate(a):
            t = wedge(wedge({a[:j]: v}, d[i]), {a[j + 1:]: 1})
            terms.append(((-1) ** j, t))
    return combine(*terms)


def coefficient(f, x, y):
    return sum(a * b * (f.get((i, j), 0) - f.get((j, i), 0))
               for i, a in x.items() for j, b in y.items())


def cert():
    e = [vec((i, 1)) for i in range(N)]
    jj = [vec((abs(t) - 1, 1 if t > 0 else -1)) for t in JCOL]
    jmap = lambda x: linear(x, jj)
    d = [{} for _ in e]
    brackets = {}
    for k, i, j, a in CE:
        need(1 <= i < j <= N and 1 <= k <= N and (i - 1, j - 1) not in d[k - 1], "CE input")
        d[k - 1][i - 1, j - 1] = F(a)
        brackets.setdefault((i - 1, j - 1), {})[k - 1] = -F(a)

    def bracket(x, y):
        return combine(*((a * b * (1 if i < j else -1), brackets.get(tuple(sorted((i, j))), {}))
                         for i, a in x.items() for j, b in y.items() if i != j))

    for v in e:
        need(not combine((1, jmap(jmap(v))), (1, v)), "J squared")
    for x, y, z in itertools.combinations(e, 3):
        need(not combine((1, bracket(x, bracket(y, z))), (1, bracket(y, bracket(z, x))),
                         (1, bracket(z, bracket(x, y)))), "Jacobi")
    for x, y in itertools.combinations(e, 2):
        n = combine((1, bracket(jmap(x), jmap(y))), (-1, bracket(x, y)),
                    (-1, jmap(bracket(jmap(x), y))), (-1, jmap(bracket(x, jmap(y)))))
        need(not n, "Nijenhuis")
    lower = e
    dims = [N]
    while lower and len(dims) <= N + 1:
        lower = list(rowbasis(bracket(x, y) for x in e for y in lower).values())
        dims.append(len(lower))
    need(dims == [12, 7, 3, 0], "ordinary lower central")
    compact = []
    series = [0]
    for _ in range(N + 1):
        current = rowbasis(compact)
        constraints = []
        for x in e:
            for cols in (e, jj):
                maps = [sparse_remainder(bracket(v, x), current) for v in cols]
                constraints.extend(vec(*((i, z.get(k, 0)) for i, z in enumerate(maps))) for k in range(N))
        new = kernel(constraints)
        series.append(len(new))
        if rowbasis(new) == current:
            break
        compact = new
    need(series == [0, 2, 4, 6, 6], "J central plateau")
    need(rowbasis(compact) == rowbasis(e[6:]), "plateau subspace")
    rf, im = [{(i - 1, j - 1): F(c) for i, j, c in terms} for terms in (REAL, IMAG)]
    for x, y in itertools.product(e, repeat=2):
        need(coefficient(rf, jmap(x), y) == -coefficient(im, x, y), "complex type real")
        need(coefficient(im, jmap(x), y) == coefficient(rf, x, y), "complex type imaginary")
    need(not differential(rf, d) and not differential(im, d), "closed complex form")
    r2 = combine((1, wedge(rf, rf)), (-1, wedge(im, im)))
    i2 = combine((2, wedge(rf, im)))
    r3 = combine((1, wedge(r2, rf)), (-1, wedge(i2, im)))
    i3 = combine((1, wedge(i2, rf)), (1, wedge(r2, im)))
    odd = tuple(range(0, N, 2))
    need(r3.get(odd, 0) == -6 and not i3.get(odd, 0), "top complex coefficient")
    print("Jacobi=0; lower central dimensions=12,7,3,0; nilpotency class=3")
    print("J^2=-I; Nijenhuis=0; ascending J dimensions=0,2,4,6,6; plateau=vertical")
    print("Omega type=(2,0); dOmega=0; Omega^3 on (1,3,5,7,9,11)=-6")


def mutations():
    changes = []
    for tup in CE:
        line = "    " + repr(tup) + ","
        # Fourteen independently changed CE coordinates.
        changes.append((line, "    " + repr((*tup[:-1], 0)) + ","))
    for i in range(0, N, 2):
        line = "    %d, %d," % (JCOL[i], JCOL[i + 1])
        changes.append((line, "    %d, %d," % (JCOL[i], -JCOL[i + 1])))
    for tup in REAL + IMAG:
        line = "    " + repr(tup) + ","
        changes.append((line, "    " + repr((*tup[:-1], -tup[-1])) + ","))
    return changes


def mutate():
    src = Path(__file__).read_bytes()
    text = src.decode("ascii")
    need(b"\r" not in src and src.endswith(b"\n"), "LF")
    need(max(map(len, src.splitlines())) <= 115, "line width")
    branch = ast.parse(text)
    need(all(type(n).__name__ not in {"Div", "Assert"} for n in ast.walk(branch)), "syntax restrictions")
    kinds = (int, str, bytes, bool, type(None))
    need(all(type(n.value) in kinds for n in ast.walk(branch) if isinstance(n, ast.Constant)), "literal")
    lines = text.splitlines(keepends=True)
    changes = mutations()
    with tempfile.TemporaryDirectory() as work:
        path = os.path.join(work, "mutant.py")
        for old, new in changes:
            inds = [i for i, line in enumerate(lines) if line == old + "\n"]
            need(len(inds) == 1 and old != new, "unique mutation target")
            changed = lines[:]
            changed[inds[0]] = new + "\n"
            with open(path, "wb") as handle:
                handle.write("".join(changed).encode("ascii"))
            for flags in (["-B", "-S"], ["-B", "-S", "-O"]):
                p = subprocess.run([sys.executable] + flags + [path], capture_output=True, check=False)
                need(p.returncode != 0 and b"ValueError: failed:" in p.stderr, "mutation survived " + old)
    print("physical single-line mutations killed in both modes: %d/%d" % (len(changes), len(changes)))


if __name__ == "__main__":
    cert()
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    else:
        need(not sys.argv[1:], "arguments")
