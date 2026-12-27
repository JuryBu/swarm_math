"""Exact finite witness and mutation checks. No test proves the infinite Burnside theorem."""
import ast
import itertools
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path


def ck(value, label):
    if not value:
        raise ValueError("mathematical check: " + label)


class Group:
    def __init__(self, items, op, one):
        self.items = [one] + [x for x in items if x != one]
        ix = {x: i for i, x in enumerate(self.items)}
        self.tab = [[ix[op(x, y)] for y in self.items] for x in self.items]
        self.all = frozenset(range(len(ix)))
        self.inv = [row.index(0) for row in self.tab]
        self.orders = [next(k for k in range(1, len(ix) + 1) if self.pw(a, k) == 0) for a in self.all]
        self.exp = math.lcm(*self.orders)
        ck(all(self.tab[self.inv[a]][a] == 0 for a in self.all), "two-sided inverse")
        ck(all(self.tab[self.tab[a][b]][c] == self.tab[a][self.tab[b][c]]
               for a in self.all for b in self.all for c in self.all), "associative table")

    def mul(self, a, b):
        return self.tab[a][b]

    def pw(self, a, k):
        x = 0
        for _ in range(k):
            x = self.mul(x, a)
        return x

    def conj(self, a, g):
        return self.mul(self.mul(self.inv[g], a), g)

    def comm(self, a, b):
        return self.mul(self.inv[a], self.conj(a, b))

    def span(self, gens):
        seen, todo = {0}, [0]
        while todo:
            a = todo.pop()
            for g in gens:
                b = self.mul(a, g)
                if b not in seen:
                    seen.add(b)
                    todo.append(b)
        return frozenset(seen)

    def subgroups(self):
        trivial = frozenset({0})
        seen, todo = {trivial}, [trivial]
        while todo:
            a = todo.pop()
            for g in self.all - a:
                b = self.span(a | {g})
                if b not in seen:
                    seen.add(b)
                    todo.append(b)
        return seen

    def mal(self, h):
        return all(not (h & {self.conj(a, g) for a in h} - {0}) for g in self.all - h)

    def center(self, a):
        return frozenset(b for b in self.all if self.comm(a, b) == 0)

    def marg(self, m):
        pm = [self.pw(x, m) for x in self.all]
        w = [[self.comm(pm[x], y) for y in self.all] for x in self.all]
        return frozenset(t for t in self.all
                         if all(w[self.mul(t, x)][y] == w[x][y] and w[x][self.mul(t, y)] == w[x][y]
                                for x in self.all for y in self.all))

    def quotient(self, n):
        cosets = {frozenset(self.mul(g, t) for t in n) for g in self.all}
        where = {h: c for c in cosets for h in c}
        return Group(sorted(cosets, key=min), lambda a, b: where[self.mul(min(a), min(b))], n)


def symmetric(n, alternating):
    one = tuple(range(n))
    def even(p):
        return sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n)) % 2 == 0
    items = [p for p in itertools.permutations(one) if not alternating or even(p)]
    return Group(items, lambda a, b: tuple(a[i] for i in b), one)


def dihedral(n, twist=0):
    items = list(itertools.product(range(n), range(2)))
    def prod(x, y):
        a, b = x
        c, d = y
        return ((a + (-1 if b else 1) * c + twist * b * d) % n, (b + d) % 2)
    return Group(items, prod, (0, 0))


def affine(q, h, scalar):
    items = list(itertools.product(range(q), range(h)))
    def prod(x, y):
        return ((x[0] + pow(scalar, x[1], q) * y[0]) % q, (x[1] + y[1]) % h)
    return Group(items, prod, (0, 0))


def sl():
    items = [(a, b, c, d) for a, b, c, d in itertools.product(range(3), repeat=4) if (a*d - b*c) % 3 == 1]
    def prod(x, y):
        a, b, c, d = x
        p, q, r, s = y
        return tuple(v % 3 for v in (a*p + b*r, a*q + b*s, c*p + d*r, c*q + d*s))
    return Group(items, prod, (1, 0, 0, 1))


def signature(g):
    return Counter((len(h) for h in g.subgroups() if 1 < len(h) < len(g.all) and g.mal(h)))


def laws(g):
    pairs = list(itertools.product(g.all, repeat=2))
    first = all(g.pw(g.comm(a, b), 2) == 0 for a, b in pairs)
    second = all(g.comm(g.pw(a, 3), g.pw(b, 3)) == 0 for a, b in pairs)
    return first, second


def reduced(g, edge, letters):
    # Normal form transversal: g = representative * edge element in each vertex.
    # Store alternating nontrivial representatives followed by an edge coefficient.
    decomp = {}
    for a in sorted(g.all):
        if a not in decomp:
            for d in edge:
                decomp[g.mul(a, d)] = (a, d)
    stack, carry = [], 0
    for side, letter in letters:
        x = g.mul(carry, letter)
        if stack and stack[-1][0] == side:
            x = g.mul(stack.pop()[1], x)
        representative, carry = decomp[x]
        if representative != 0:
            stack.append((side, representative))
    return tuple(stack), carry


def tree_check(g, edge):
    outside = next(i for i in g.all - edge if g.orders[i] == 2)
    u, v = (0, outside), (1, outside)
    for k in range(1, 19):
        ck(len(reduced(g, edge, [u, v] * k)[0]) == 2 * k, "translation length")
    ck(reduced(g, edge, [u, v, v, u]) == ((), 0), "reflection cancellation")
    d = next(iter(edge - {0}))
    ck(reduced(g, edge, [(0, d), (1, g.inv[d])]) == ((), 0), "edge identification")
    for x in g.all:
        for y in g.all:
            for e in edge:
                left = [(0, g.mul(x, e)), (1, y)]
                right = [(0, x), (1, g.mul(e, y))]
                ck(reduced(g, edge, left) == reduced(g, edge, right), "edge slide")
            ck(reduced(g, edge, [(1, x), (1, y)]) == reduced(g, edge, [(1, g.mul(x, y))]), "vertex product")


def dihedral_check(n):
    g = dihedral(n)
    i, j = (g.items.index(x) for x in ((0, 1), (1, 1)))
    r = g.mul(i, j)
    ck(g.orders[r] == n, "rotation order")
    if n % 2:
        h = (n + 1) // 2
        ck(g.conj(i, g.pw(r, h)) == j, "odd midpoint")
        ck(len(g.center(i)) == 2, "odd reflection centralizer")
        for a in g.all:
            if g.orders[a] > 2:
                ck(g.conj(a, i) == g.inv[a], "rotation inversion")
    else:
        z = g.pw(r, n // 2)
        ck(g.orders[z] == 2 and z in g.center(i) and z in g.center(j), "common half turn")


def sat_check(g, rho):
    d = frozenset(rho)
    ck(all(rho[rho[x]] == rho[x] for x in g.all), "idempotent")
    ck(all(rho[g.mul(x, y)] == g.mul(rho[x], rho[y]) for x in g.all for y in g.all), "retraction")
    saturated = all(g.center(a) <= d for a in d - {0})
    ck(g.mal(d) == saturated, "centralizer saturation equivalence")
    return saturated


def lie_check():
    # Lie bracket in the free associative algebra on X,Y (untruncated integer words).
    def bracket(a, b):
        res = Counter()
        for s, x in a.items():
            for t, y in b.items():
                res[s + t] += x * y
                res[t + s] -= x * y
        return {w: c for w, c in res.items() if c}
    x, y = {"X": 1}, {"Y": 1}
    ck(bracket(bracket(x, y), y) == {"XYY": 1, "YXY": -2, "YYX": 1}, "right Engel slot")
    ck(bracket(x, bracket(y, y)) == {}, "wrong nested slot control")


def suite():
    a, s = symmetric(4, True), symmetric(3, False)
    d, q, h, t = dihedral(4), dihedral(4, 2), affine(7, 3, 2), sl()
    ck([len(g.all) for g in [a, s, d, q, h, t]] == [12, 6, 8, 8, 21, 24], "orders")
    ck([g.exp for g in [a, s, d, q, h, t]] == [6, 6, 4, 4, 21, 12], "exponents")
    ck([signature(g) for g in [a, s, d, q, h, t]] ==
       [{3: 4}, {2: 3}, {}, {}, {3: 7}, {}], "all proper nontrivial malnormal subgroups")
    ck(laws(a) == (True, True) and laws(s) == (False, False), "counterexample laws")
    ck(laws(q) == (True, False) and laws(h) == (False, True), "independence controls")
    edge_a = frozenset(i for i in a.all if a.items[i][0] == 0)
    edge_s = frozenset(i for i in s.all if s.items[i][0] == 0)
    ck(len(edge_a) == 3 and a.mal(edge_a) and len(edge_s) == 2 and s.mal(edge_s), "edge complements")
    v4 = frozenset(i for i in a.all if a.orders[i] <= 2)
    ck(len(v4) == 4 and a.span(v4) == v4 and not a.mal(v4), "normal kernel")
    ck(all(a.conj(x, y) in v4 for x in v4 for y in a.all), "kernel normality")
    ck(all(a.conj(x, y) != x for x in v4 - {0} for y in edge_a - {0}), "fixed-point-free action")
    ck(all(a.comm(x, y) == 0 for x in v4 for y in v4), "kernel commutes")
    ck(sum(g == 2 for g in d.orders) == 5 and sum(g == 2 for g in q.orders) == 1, "dihedral quaternion")
    ck(sum(g == 2 for g in t.orders) == 1, "SL unique involution")
    m9 = dihedral(9)
    z = m9.marg(6)
    ck(z == frozenset(i for i in m9.all if m9.items[i] in [(0, 0), (3, 0), (6, 0)]), "first marginal")
    quotient = m9.quotient(z)
    ck(len(quotient.all) == 6 and quotient.marg(6) == quotient.all, "second marginal")
    ck(a.marg(6) == a.all and q.marg(4) == q.all and h.marg(21) == h.all, "word law implies marginal")
    ck(m9.marg(3) == {0} and t.marg(6) == t.all, "odd marginal and central powers")
    for g, e in ((a, edge_a), (s, edge_s)):
        tree_check(g, e)
    for n in (3, 4, 5, 6, 8, 9, 12):
        dihedral_check(n)
    rho = [h.items.index((0, b)) for _, b in h.items]
    ck(sat_check(h, rho), "positive retract")
    ab = affine(7, 3, 1)
    ck(not sat_check(ab, [ab.items.index((0, b)) for _, b in ab.items]), "unsaturated cyclic retract")
    lie_check()


# Replacement sites change actual mathematics/inputs in temporary source files, never expected answers.
MUTATIONS = [
    ("symmetric(4, True)", "symmetric(4, False)"),
    ("symmetric(3, False)", "symmetric(3, True)"),
    ("dihedral(4, 2)", "dihedral(4, 0)"),
    ("affine(7, 3, 2)", "affine(7, 3, 1)"),
    ("a*d - b*c", "a*d + b*c"),
    ("a*q + b*s", "a*q + b*r"),
    ("c*p + d*r", "c*q + d*r"),
    ("(-1 if b else 1)", "(1 if b else 1)"),
    ("twist * b * d", "twist * b"),
    ("pow(scalar, x[1], q)", "pow(scalar, y[1], q)"),
    ("for g in self.all - h", "for g in self.all"),
    ("{self.conj(a, g) for a in h}", "{a for a in h}"),
    ("self.mul(self.inv[a], self.conj(a, b))", "self.mul(a, self.conj(a, b))"),
    ("g.pw(g.comm(a, b), 2)", "g.pw(g.comm(a, b), 1)"),
    ("g.pw(a, 3), g.pw(b, 3)", "g.pw(a, 2), g.pw(b, 2)"),
    ("a.items[i][0] == 0", "a.items[i][0] != 0"),
    ("s.items[i][0] == 0", "s.items[i][1] == 0"),
    ("a.orders[i] <= 2", "a.orders[i] <= 3"),
    ("pm = [self.pw(x, m)", "pm = [self.pw(x, m + 1)"),
    ("and w[x][self.mul(t, y)] == w[x][y]", "and w[x][self.mul(t, y)] != w[x][y]"),
    ("m9.quotient(z)", "m9.quotient(frozenset({0}))"),
    ("u, v = (0, outside), (1, outside)", "u, v = (0, outside), (0, outside)"),
    ("if representative != 0:", "if representative == 0:"),
    ("g.mul(carry, letter)", "g.mul(letter, carry)"),
    ("g.mul(stack.pop()[1], x)", "g.mul(x, stack.pop()[1])"),
    ("(n + 1) // 2", "(n - 1) // 2"),
    ("g.pw(r, n // 2)", "g.pw(r, n // 2 - 1)"),
    ("h.items.index((0, b))", "h.items.index((1, b))"),
    ("ab = affine(7, 3, 1)", "ab = affine(7, 3, 2)"),
    ("res[t + s] -= x * y", "res[t + s] += x * y"),
]


def check_source(src):
    ck(src.isascii() and b"\r" not in src and not src.startswith(b"#!"), "encoding and line endings")
    ck(max(map(len, src.splitlines())) <= 115 and ("bit_" + "count").encode() not in src, "source width and API")
    for node in ast.walk(ast.parse(src)):
        ck(not isinstance(node, (ast.Div, ast.Assert)), "exact syntax")
        if isinstance(node, ast.Constant):
            ck(type(node.value).__name__ not in ("float", "complex"), "exact literals")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            ck(node.func.id not in ("float", "complex"), "exact calls")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--subject"]:
        suite()
        return
    src = Path(__file__).read_bytes()
    check_source(src)
    suite()
    body, rest = src.decode().split("# Replacement sites", 1)
    flags = ["-B", "-S"] + (["-O"] if not __debug__ else [])
    with tempfile.TemporaryDirectory() as tmp:
        for j, (old, new) in enumerate(MUTATIONS, 1):
            ck(body.count(old) == 1, "unique mutation site " + str(j))
            file = Path(tmp, "subject_" + str(j) + ".py")
            file.write_bytes((body.replace(old, new) + "# Replacement sites" + rest).encode("ascii"))
            result = subprocess.run([sys.executable] + flags + [os.fspath(file), "--subject"],
                                    capture_output=True, timeout=40)
            ck(result.returncode != 0 and (b"mathematical check:" in result.stderr or
               b"not in list" in result.stderr or b"KeyError:" in result.stderr), "escaped mutation " + str(j))
            print("KILL %02d %s" % (j, old))
    print("PASS: exact finite groups, two marginal layers, dihedral and amalgam controls, retracts and brackets.")
    print("PASS: %d/%d independently written source mutants rejected." % (len(MUTATIONS), len(MUTATIONS)))


if __name__ == "__main__":
    main()
