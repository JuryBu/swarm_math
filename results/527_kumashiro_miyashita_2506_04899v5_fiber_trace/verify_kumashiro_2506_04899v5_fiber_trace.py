"""Exact graded canonical dual, homomorphisms and trace over the rationals.

One-letter algebras are listed in RINGS. Ring monomials have an external
degree and a pair (branch, nilpotent-index); ONE is the common residue.
For P=Q[t], omega=Hom_P(R/H0,P(-h)), h=deg(t). Transposing multiplication
over P determines the module on every degree, not a truncation of omega.
The reported tests check complete trace subspaces in the stated window.
"""
import ast
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")
ONE = (-1, 0)
RINGS = {
    "L": "Q[z]", "D": "Q[z,x]/(x^2)", "N": "Q[z,x,y]/(x,y)^2",
    "E": "Q[z,x]/(x^2,zx)", "F": "Q[z,x]/(x^3,zx^2)",
    "C": "Q[s^2,s^3]", "H": "Q[s^3,s^4,s^5]",
    "I": "Q[u]/(u^2)", "J": "Q[u,v]/(u,v)^2", "K": "Q[u]/(u^3)",
}
AR = "IJK"
LIMIT = 8


class Invalid(Exception):
    pass


def need(test, tag):
    if not test:
        raise Invalid(tag)


def echelon(rows, width):
    rows = [list(map(Q, r)) for r in rows if any(r)]
    rank = 0
    piv = []
    for c in range(width):
        i = next((j for j in range(rank, len(rows)) if rows[j][c]), None)
        if i is None:
            continue
        rows[i], rows[rank] = rows[rank], rows[i]
        inv = Q(1, rows[rank][c])
        row = [v * inv for v in rows[rank]]
        rows[rank] = row
        for j, other in enumerate(rows):
            if j != rank and other[c]:
                rows[j] = [v - other[c] * w for v, w in zip(other, row)]
        piv.append(c)
        rank += 1
    return rows[:rank], piv


def kernel(rows, n):
    mat, piv = echelon(rows, n)
    sol = []
    for j in range(n):
        if j not in piv:
            x = [Q(0)] * n
            x[j] = Q(1)
            for i, p in enumerate(piv):
                x[p] = -mat[i][j]
            sol.append(x)
    return sol


def unit(n, i):
    return [int(j == i) for j in range(n)]


def coords(cols, y):
    n = len(y)
    need(len(cols) == n, "parameter-rank")
    eq = [[c[i] for c in cols] + [y[i]] for i in range(n)]
    mat, piv = echelon(eq, n)
    need(len(piv) == n, "parameter-basis")
    return [r[-1] for r in mat]


def indices(a, d, reduced):
    if d <= 0:
        return ()
    if a in AR:
        if reduced:
            return ()
        if a == "K":
            return (0,) if d <= 2 else ()
        return tuple(range(2 if a == "J" else 1)) if d == 1 else ()
    if a in ("C", "H"):
        return (0,) if d >= (2 if a == "C" else 3) else ()
    ids = [0]
    if a in ("D", "N", "F") or (a == "E" and d == 1 and not reduced):
        ids.append(1)
    if a == "N" or (a == "F" and d == 2 and not reduced):
        ids.append(2)
    return tuple(ids)


def branch_gens(a):
    if a == "C":
        return ((2, 0), (3, 0))
    if a == "H":
        return ((3, 0), (4, 0), (5, 0))
    return tuple((1, i) for i in indices(a, 1, False))


class Ring:
    def __init__(self, kinds):
        self.kinds = kinds
        self.h = next(i for i in range(1, 7) if all(a in AR or 0 in indices(a, i, True) for a in kinds))
        self.gens = [(d, (j, i)) for j, a in enumerate(kinds) for d, i in branch_gens(a)]
        self.par = [(j, 0) for j, a in enumerate(kinds) if a not in AR]

    @lru_cache(None)
    def basis(self, d, red):
        if d == 0:
            return (ONE,)
        return tuple((j, i) for j, a in enumerate(self.kinds) for i in indices(a, d, red))

    def product(self, e, v, d, w, red):
        if v == ONE:
            b = w
        elif w == ONE:
            b = v
        else:
            if v[0] != w[0]:
                return None
            a = self.kinds[v[0]]
            if a == "N" and v[1] and w[1]:
                return None
            b = (v[0], v[1] + w[1])
        return b if b in self.basis(e + d, red) else None

    def mul(self, d, col, e, mons, red):
        src = self.basis(d, red)
        dst = self.basis(e + d, red)
        need(len(src) == len(col), "multiplication-source")
        out = [0] * len(dst)
        for m in mons:
            for k, b in enumerate(src):
                if col[k]:
                    p = self.product(e, m, d, b, red)
                    if p is not None:
                        out[dst.index(p)] += col[k]
        return out

    @lru_cache(None)
    def lift(self, d, v, k):
        if k == 0:
            names = self.basis(d, True)
            return unit(len(names), names.index(v))
        return self.mul(d + (k - 1) * self.h, self.lift(d, v, k - 1), self.h, self.par, True)

    def free_basis(self):
        gens = []
        top = 3 * self.h + 6
        for d in range(top + 1):
            src = self.basis(d, True)
            cols = [self.lift(e, u, (d - e) // self.h) for e, u in gens if (d - e) % self.h == 0]
            for j, v in enumerate(src):
                y = unit(len(src), j)
                if len(echelon(cols + [y], len(src))[1]) > len(cols):
                    gens.append((d, v))
                    cols.append(y)
            need(len(cols) == len(src), "basis-cover")
        need(all(e <= top - self.h for e, u in gens), "parameter-tail")
        expected = sum(self.h * {"D": 2, "N": 3, "F": 2}.get(a, 1) for a in self.kinds if a not in AR)
        need(len(gens) == expected, "generic-length")
        return gens


def canonical(r):
    g = r.free_basis()
    h = r.h
    wdeg = [h - e for e, v in g]
    actions = []
    for shift, x in r.gens:
        act = [[] for _ in g]
        for i, (d, u) in enumerate(g):
            a = d + shift
            y = r.mul(d, r.lift(d, u, 0), shift, [x], True)
            use = [(j, (a - e) // h) for j, (e, v) in enumerate(g) if a >= e and (a - e) % h == 0]
            cols = [r.lift(*g[j], k) for j, k in use]
            for (j, k), c in zip(use, coords(cols, y)):
                if c:
                    need(wdeg[i] + h * k == wdeg[j] + shift, "dual-degree")
                    act[j].append((i, k, c))
        actions.append((shift, x, act))
    return wdeg, actions


def hom(r, w, acts, delta):
    ds = [p + delta for p in w]
    bas = [r.basis(d, False) for d in ds]
    var = [(i, j) for i, b in enumerate(bas) for j in range(len(b))]
    eq = []
    for shift, x, mat in acts:
        for i in range(len(ds)):
            target = r.basis(ds[i] + shift, False)
            eqs = [[0] * len(var) for b in target]
            for a, (l, j) in enumerate(var):
                col = unit(len(bas[l]), j)
                if l == i:
                    y = r.mul(ds[l], col, shift, [x], False)
                    for b, val in enumerate(y):
                        eqs[b][a] += val
                for m, k, coeff in mat[i]:
                    if m == l:
                        y = col
                        for power in range(k):
                            y = r.mul(ds[l] + power * r.h, y, r.h, r.par, False)
                        need(len(y) == len(target), "dual-target")
                        for b, val in enumerate(y):
                            eqs[b][a] -= coeff * val
            eq.extend(eqs)
    return var, kernel(eq, len(var))


def trace(r):
    w, acts = canonical(r)
    vals = [[] for d in range(LIMIT + 1)]
    homdims = []
    for delta in range(-max(w), LIMIT - min(w) + 1):
        var, kern = hom(r, w, acts, delta)
        homdims.append(len(kern))
        for vec in kern:
            for i, p in enumerate(w):
                d = p + delta
                if 0 <= d <= LIMIT:
                    y = [vec[b] for b, (l, j) in enumerate(var) if l == i]
                    if any(y):
                        vals[d].append(y)
    for d in range(r.h, LIMIT + 1):
        for y in vals[d - r.h]:
            vals[d].append(r.mul(d - r.h, y, r.h, r.par, False))
        vals[d] = echelon(vals[d], len(r.basis(d, False)))[0]
    return w, homdims, vals


def desired(kinds, tags, d, v):
    if v == ONE:
        return tags[0] == "a"
    j, i = v
    tag, kind = tags[j], kinds[j]
    if tag in "am":
        return True
    if tag == "s":
        return d >= 2
    if tag == "n":
        return i != 0
    if tag == "o":
        return d == (2 if kind == "K" else 1)
    if tag == "0":
        return False
    raise Invalid("ideal-name")


# Each line is an independent mathematical fixture. a=whole, m=maximal,
# s=maximal squared (standard graded F), n=nilradical of N, o=socle.
CASES = (
    ("L", "a"),
    ("D", "a"),
    ("C", "a"),
    ("H", "m"),
    ("N", "n"),
    ("E", "m"),
    ("F", "m"),
    ("LL", "aa"),
    ("DD", "mm"),
    ("EE", "mm"),
    ("ED", "mm"),
    ("FF", "ss"),
    ("FD", "sm"),
    ("DF", "ms"),
    ("FL", "sm"),
    ("FE", "sm"),
    ("FC", "sm"),
    ("FH", "sm"),
    ("FN", "sn"),
    ("NN", "nn"),
    ("NL", "nm"),
    ("NC", "nm"),
    ("NH", "nm"),
    ("HD", "mm"),
    ("HE", "mm"),
    ("CD", "mm"),
    ("EI", "mo"),
    ("EJ", "mo"),
    ("EK", "mo"),
    ("FI", "mo"),
    ("FJ", "mo"),
    ("FK", "mo"),
    ("DI", "mo"),
    ("DJ", "mo"),
    ("DK", "mo"),
    ("NI", "no"),
    ("NJ", "no"),
    ("NK", "no"),
    ("CK", "mo"),
    ("HK", "mo"),
    ("KF", "om"),
    ("IL", "om"),
)


def check_case(index):
    kinds, tags = CASES[index]
    r = Ring(kinds)
    w, hd, vals = trace(r)
    ranks = []
    for d in range(LIMIT + 1):
        b = r.basis(d, False)
        tar = [unit(len(b), i) for i, v in enumerate(b) if desired(kinds, tags, d, v)]
        obs, piv = echelon(vals[d], len(b))
        need(obs == echelon(tar, len(b))[0], "trace-" + kinds + "-" + str(d))
        ranks.append(len(piv))
    return (kinds, tuple(w), tuple(hd), tuple(ranks))


def art_dual(kind):
    r = object.__new__(Ring)
    r.kinds = kind
    b = [(d, v) for d in range(3) for v in r.basis(d, False)]
    mats = []
    for shift, i in branch_gens(kind):
        mat = [[int((a, v) == (d + shift, r.product(shift, (0, i), d, u, False)))
                for d, u in b] for a, v in b]
        for p in range(len(b)):
            for q in range(len(b)):
                if mat[p][q]:
                    need(-b[q][0] == -b[p][0] + shift, "dual-homogeneous")
        mats.append(mat)
    # The column spaces of the transposes span the maximal ideal times
    # the canonical module. The quotient has dimension equal to the type.
    top = len(b) - len(echelon([v for mat in mats for v in mat], len(b))[1])
    need(top == (2 if kind == "J" else 1), "artin-type")
    degrees = tuple(sorted(-d for d, u in b))
    need(degrees == {"I": (-1, 0), "J": (-1, -1, 0), "K": (-2, -1, 0)}[kind], "artin-dual-shifts")
    return degrees, top


def controls():
    need(kernel([[2, 3]], 2) == [[Q(-3, 2), 1]], "rational-kernel")
    need(coords([[1, 1], [1, -1]], [1, 0]) == [Q(1, 2), Q(1, 2)], "linear-decomposition")
    for k in AR:
        art_dual(k)
    for kinds, expected in (("LL", [0, 1]), ("FD", [0, 0, 0, 1]), ("F", [0, 1]), ("N", [0, 0, 1])):
        w, acts = canonical(Ring(kinds))
        need(sorted(w) == expected, "canonical-shifts")
    # Independent counting for F x D: three degree-zero ring generators of
    # omega, and the formulas for their images in the manuscript.
    f = Ring("FD")
    w, a = canonical(f)
    for i, val in enumerate((0, 2, 7, 4, 4)):
        _, ker = hom(f, w, a, i)
        need(len(ker) == val, "counterexample-hom-" + str(i))


def run():
    controls()
    for j in range(len(CASES)):
        result = check_case(j)
        print(*result, sep=" | ")


# MUTATION HARNESS: modify exactly one line of the actual source on disk.
def mutations():
    for index, (kinds, tags) in enumerate(CASES):
        line = '    ("%s", "%s"),' % (kinds, tags)
        alt = ("m" if tags[0] == "a" else "0") + tags[1:]
        yield line, line.replace('"' + tags + '"', '"' + alt + '"'), str(index)
    specs = (
        ("x[p] = -mat[i][j]", "x[p] = mat[i][j]", "control"),
        ("inv = Q(1, rows[rank][c])", "inv = Q(1)", "control"),
        ("return [r[-1] for r in mat]", "return [-r[-1] for r in mat]", "control"),
        ("wdeg = [h - e for e, v in g]", "wdeg = [h + e for e, v in g]", "control"),
        ("act[j].append((i, k, c))", "act[j].append((i, k, -c))", "control"),
        ("eqs[b][a] -= coeff * val", "eqs[b][a] += coeff * val", "control"),
        ('if a == "N" and v[1] and w[1]:', 'if a == "N" and v[1] == 2 and w[1]:', "4"),
        ('(a == "F" and d == 2 and not reduced)', '(a == "F" and d == 3 and not reduced)', "control"),
        ("return i != 0", "return i == 0", "4"),
        ("if c:", "if c < 0:", "control"),
        ("if v[0] != w[0]:", "if v[0] == w[0]:", "control"),
        ("return (0,) if d <= 2 else ()", "return (0,) if d <= 1 else ()", "control"),
        ("b = (v[0], v[1] + w[1])", "b = (v[0], max(v[1], w[1]))", "control"),
        ("if d <= 0:", "if d <= 1:", "control"),
        ("            b = v\n", "            b = ONE\n", "control"),
        ("ids.append(2)", "ids.append(3)", "control"),
        ("if reduced:", "if not reduced:", "control"),
        ('if a == "K":', 'if a in "KJ":', "control"),
        ("return d >= 2", "return d >= 3", "12"),
        ('return d == (2 if kind == "K" else 1)', "return d == 1", "28"),
        ("out[dst.index(p)] += col[k]", "out[dst.index(p)] += 0 * col[k]", "control"),
        ("x[j] = Q(1)", "x[j] = Q(0)", "control"),
        ("return [int(j == i)", "return [int(j != i)", "control"),
        ("for d in range(top + 1):", "for d in range(1):", "control"),
        ("v - other[c] * w", "v + other[c] * w", "control"),
        ('if a == "N" or (a == "F"', 'if a == "D" or (a == "F"', "control"),
        ("eqs[b][a] += val", "eqs[b][a] += 2 * val", "control"),
        ("if m == l:", "if m == l and coeff < 0:", "control"),
        ("return var, kernel(eq, len(var))", "return var, kernel([], len(var))", "control"),
    )
    yield from specs


def audit_source(src):
    src.encode("ascii")
    need("\r" not in src and src.endswith("\n"), "line-endings")
    need(max(map(len, src.splitlines())) <= 115, "line-bound")
    need("bit_" + "count" not in src and not src.startswith("#!"), "tokens")
    tree = ast.parse(src)
    for n in ast.walk(tree):
        need(not isinstance(n, (ast.Div, ast.Assert)), "syntax")
        need(not isinstance(n, ast.Constant) or not isinstance(n.value, float), "number-kind")


def mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    audit_source(src)
    initial, rest = src.split("# MUTATION HARNESS:", 1)
    count = 0
    with tempfile.TemporaryDirectory() as temp:
        for i, (old, new, target) in enumerate(mutations()):
            need(initial.count(old) == 1 and old != new, "mutation-site-" + str(i))
            changed = initial.replace(old, new) + "# MUTATION HARNESS:" + rest
            need(sum(x != y for x, y in zip(src.splitlines(), changed.splitlines())) == 1, "one-line")
            path = Path(temp).joinpath("mutant_%03d.py" % i)
            path.write_bytes(changed.encode("ascii"))
            for mode in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + mode + [str(path), "--probe", target]
                res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
                need(res.returncode == 23 and res.stderr == b"" and res.stdout.startswith(b"REJECT "),
                     "surviving-or-crashing-mutant-" + str(i) + "-" + str(res.returncode))
            count += 1
    print("MUTANTS %d physical, %d semantic rejections; modes normal/optimized" % (count, 2 * count))


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--probe":
        if sys.argv[2] == "control":
            controls()
        else:
            check_case(int(sys.argv[2]))
    else:
        run()
        mutate()


if __name__ == "__main__":
    try:
        main()
    except Invalid as err:
        print("REJECT", str(err))
        sys.exit(23)
