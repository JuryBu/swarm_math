"""Exact polynomial certificate in O(Mat_3); impose det=1 only where specified."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path
from tempfile import TemporaryDirectory
import ast
import subprocess
import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
I = range(3)
P = list(product(I, repeat=2))
U = {(): 1}


class Mismatch(Exception):
    pass


def eq(x, y, name):
    if x != y:
        raise Mismatch(name)


def put(p, m, c):
    p[m] = p.get(m, 0) + c
    if not p[m]:
        del p[m]


def lin(*pairs):
    out = {}
    for h, p in pairs:
        for m, c in p.items():
            put(out, m, h * c)
    return out


def merge(m, n):
    return tuple(sorted(m + n))


def times(p, q):
    out = {}
    for m, c in p.items():
        for n, d in q.items():
            put(out, merge(m, n), c * d)
    return out


def idx(i, j):
    return 3 * i + j


def g(i, j):
    return {(idx(i, j),): 1}


@lru_cache(None)
def dm(m, op):
    out = {}
    for k, v in enumerate(m):
        i, j = divmod(v, 3)
        if op < 2 and i == op:
            w = idx(2, j)
        elif op >= 2 and j == 2:
            w = idx(i, op - 2)
        else:
            continue
        put(out, merge(m[:k] + m[k + 1:], (w,)), 1)
    return tuple(out.items())


def deriv(p):
    out = {}
    for (m, n), c in p.items():
        for a, b, z in ((0, 1, 1), (1, 0, -1), (2, 3, -1), (3, 2, 1)):
            for mm, e in dm(m, a):
                for nn, f in dm(n, b):
                    put(out, (mm, nn), c * e * f * z)
    return out


def project(t):
    out = {}
    for (m, n), c in t.items():
        put(out, merge(m, n), c)
    return out


@lru_cache(None)
def mono(m, n):
    t = {(m, n): 1}
    out = {}
    power = 0
    while t:
        for u, c in project(t).items():
            put(out, u, Fraction(c, factorial(power)))
        if power > 2 * (len(m) + len(n)):
            raise Mismatch("nilpotence bound")
        t = deriv(t)
        power += 1
    return tuple(out.items())


def star(p, q):
    out = {}
    for m, c in p.items():
        for n, d in q.items():
            for w, e in mono(m, n):
                put(out, w, c * d * e)
    return out


def comm(p, q):
    return lin((1, star(p, q)), (-1, star(q, p)))


def closed(i, j, k, l):
    e = int((i, k) == (0, 1)) - int((i, k) == (1, 0))
    h = int(j == l == 2)
    a = times(g(2, j), g(2, l))
    b = times(g(i, 0), g(k, 1))
    c = times(g(i, 1), g(k, 0))
    return lin((1, times(g(i, j), g(k, l))), (e, a), (-h, b), (h, c))


def altern(seq):
    inv = sum(a > b for a, b in combinations(seq, 2))
    return (-1) ** inv


def determinant(mat, rows, cols, mult):
    out = {}
    for seq in permutations(cols):
        term = U
        for i, j in zip(rows, seq):
            term = mult(term, mat[i, j])
        out = lin((1, out), (altern(seq), term))
    return out


def adj(mat, mult):
    out = {}
    for i, j in P:
        rows = tuple(a for a in I if a != j)
        cols = tuple(b for b in I if b != i)
        c = (-1) ** (i + j)
        out[i, j] = lin((c, determinant(mat, rows, cols, mult)))
    return out


def delta(p):
    out = {}
    for m, c in p.items():
        ij = [divmod(v, 3) for v in m]
        for s in product(I, repeat=len(m)):
            left = tuple(sorted(idx(i, k) for (i, j), k in zip(ij, s)))
            right = tuple(sorted(idx(k, j) for (i, j), k in zip(ij, s)))
            put(out, (left, right), c)
    return out


def tstar(p, q):
    out = {}
    for (a, b), e in p.items():
        for (c, d), f in q.items():
            for u, x in mono(a, c):
                for v, y in mono(b, d):
                    put(out, (u, v), x * y * e * f)
    return out


def val(p, mat):
    out = 0
    for m, c in p.items():
        for v in m:
            c *= mat[v]
        out += c
    return out


def on_sl(p, det):
    # Lex with x11 > x12 > ... makes x11*x22*x33 the leading determinant term.
    lead = (0, 4, 8)
    rest = lin((1, U), (-1, det), (1, {lead: 1}))
    q = dict(p)
    done = {}
    while q:
        m, c = q.popitem()
        if all(k in m for k in lead):
            residue = list(m)
            for k in lead:
                residue.remove(k)
            for n, v in rest.items():
                put(q, merge(tuple(residue), n), c * v)
        else:
            put(done, m, c)
    return done


def coassoc(t):
    left = {}
    right = {}
    for (a, b), c in t.items():
        for (u, v), d in delta({a: 1}).items():
            put(left, (u, v, b), c * d)
        for (u, v), d in delta({b: 1}).items():
            put(right, (a, u, v), c * d)
    return left, right


def shear():
    # Each dictionary records distinct words in primitive generators.
    h = {(0, 2): {"a": 1}, (1, 2): {"b": 1}}
    for i in I:
        h[i, i] = {"": 1}
    word = {}
    for i, k in P:
        p = {}
        for a, c in h.get((i, 2), {}).items():
            for b, d in h.get((k, 2), {}).items():
                put(p, a + b, c * d)
        word[i, k] = p
    eq(word[0, 1], {"ab": 1}, "shear right column")
    eq(word[1, 0], {"ba": 1}, "opposite ordered word")
    for i, k in P:
        mixed = lin((1, word[i, k]), (1, word[k, i]))
        twice = lin((2, word[i, k]), (-1, mixed))
        expected = {"ab": 1, "ba": -1}
        orient = int((i, k) == (0, 1)) - int((i, k) == (1, 0))
        eq(twice, lin((orient, expected)), "twice the shear defect")


def trilinear():
    # Apply r_12+r_13+r_23 on basis words, to identify Ohn's two cubics.
    def action(t):
        out = {}
        for w, c in t.items():
            for i, j in combinations(I, 2):
                if w[i] == w[j] == 2:
                    for a, b, sign in ((0, 1, 1), (1, 0, -1)):
                        u = list(w)
                        u[i], u[j] = a, b
                        put(out, tuple(u), c * sign)
        return out
    volume = {s: altern(s) for s in permutations(I)}
    eq(action(volume), {}, "volume vector")
    for s in product(I, repeat=3):
        t = action({s: 1})
        eq(action(t), {}, "no second action on triples")
        correction = sum(volume.get(w, 0) * c for w, c in t.items())
        eq(correction, 2 * int(s == (2, 2, 2)), "dual volume cubic")


def verify():
    shear()
    trilinear()
    eq(idx(0, 1), 1, "row major")
    eq(idx(2, 1), 7, "row stride")
    eq(altern((2, 0, 1)), 1, "cycle parity")
    eq(altern((2, 1, 0)), -1, "transposition parity")
    mat = {(i, j): g(i, j) for i, j in P}
    det = determinant(mat, I, I, times)
    test = (1, 0, 0, 0, 1, 0, 1, 1, 1)
    eq(val(det, test), 1, "special linear point")
    eq(val(comm(g(0, 0), g(1, 1)), test), 2, "signed nonzero commutator")
    eq(delta(g(0, 1)), {((0,), (1,)): 1, ((1,), (4,)): 1, ((2,), (7,)): 1}, "matrix coproduct")
    ident = (1, 0, 0, 0, 1, 0, 0, 0, 1)
    for i, j, k, l in product(I, repeat=4):
        a, b = mat[i, j], mat[k, l]
        t = {(next(iter(a)), next(iter(b))): 1}
        sq = deriv(deriv(t))
        if (i, j, k, l) == (0, 2, 1, 2):
            eq(sq, {((6,), (7,)): -2, ((7,), (6,)): 2}, "mixed second tensor")
        eq(project(sq), {}, "second derivative after multiplication")
        eq(deriv(sq), {}, "third derivative before multiplication")
        ab = star(a, b)
        eq(ab, closed(i, j, k, l), "coordinate product")
        eq(val(ab, ident), int(i == j and k == l), "counit multiplicativity")
        eq(delta(ab), tstar(delta(a), delta(b)), "bialgebra product")
    for p, q, r in product(mat.values(), repeat=3):
        eq(star(star(p, q), r), star(p, star(q, r)), "associativity")
    for j, l in P:
        p = {}
        for i, k in P:
            t = tuple(sorted((i, k)))
            p[t] = lin((1, p.get(t, {})), (1, comm(mat[i, j], mat[k, l])))
        eq(any(p.values()), False, "ordinary polynomial coaction")
    for i in I:
        for j, k in combinations(I, 2):
            eq(comm(mat[i, k], mat[i, j]), {}, "row relation")
    for i, k in combinations(I, 2):
        for j, l in combinations(I, 2):
            ad = comm(mat[i, j], mat[k, l])
            bc = comm(mat[i, l], mat[k, j])
            eq(ad, bc, "minor relation")
    for a in mat.values():
        left, right = coassoc(delta(a))
        eq(left, right, "coassociativity on matrix generators")
    ds = determinant(mat, I, I, star)
    eq(ds, det, "row-ordered determinant")
    eq(on_sl(ds, det), U, "special linear quantum determinant")
    eq(on_sl(star(ds, U), det), U, "inverse on the right")
    eq(on_sl(star(U, ds), det), U, "inverse on the left")
    co = adj(mat, star)
    eq(co, adj(mat, times), "all signed quantum minors are ordinary")
    twice = adj(co, times)
    for i, j in P:
        a = mat[i, j]
        eq(comm(ds, a), {}, "central determinant")
        eq(star(det, a), times(det, a), "determinant multiplies classically")
        eq(star(U, a), a, "left unit")
        eq(star(a, U), a, "right unit")
        want = det if i == j else {}
        lhs = lin(*[(1, star(co[i, k], mat[k, j])) for k in I])
        rhs = lin(*[(1, star(mat[i, k], co[k, j])) for k in I])
        eq(lhs, want, "left inverse times determinant")
        eq(rhs, want, "right inverse times determinant")
        eq(twice[i, j], times(det, a), "adjugate squared before specialization")
        eq(on_sl(twice[i, j], det), a, "special linear involution")
    dd = {(a, b): x * y for a, x in det.items() for b, y in det.items()}
    eq(delta(det), dd, "group-like determinant")
    eq(val(det, ident), 1, "counit of determinant")
    # Quotient by det-1 is a bialgebra quotient; D and its inverse there are 1.
    # Check inversion anti-multiplicativity by clearing denominators on Mat_3.
    for i, j, k, l in product(I, repeat=4):
        original = star(mat[i, j], mat[k, l])
        subs = {}
        for m, c in original.items():
            term = U
            for v in m:
                term = times(term, co[divmod(v, 3)])
            subs = lin((1, subs), (c, term))
        eq(subs, star(co[k, l], co[i, j]), "antipode reverses product")


MUTANTS = [
    ('return 3 * i + j', 'return 3 * j + i'),
    ('return 3 * i + j', 'return 2 * i + j'),
    ('w = idx(2, j)', 'w = idx(1, j)'),
    ('w = idx(i, op - 2)', 'w = idx(i, 3 - op)'),
    ('if op < 2 and i == op:', 'if op < 2 and i == 1 - op:'),
    ('elif op >= 2 and j == 2:', 'elif op >= 2 and j == 2 and i != 0:'),
    ('put(out, (mm, nn), c * e * f * z)', 'put(out, (mm, nn), -c * e * f * z)'),
    ('put(out, (mm, nn), c * e * f * z)', 'put(out, (mm, nn), c * e * f)'),
    ('put(out, (mm, nn), c * e * f * z)', 'put(out, (mm, nn), 2 * c * e * f * z)'),
    ('put(out, merge(m, n), c)', 'put(out, merge(m, m), c)'),
    ('put(out, u, Fraction(c, factorial(power)))', 'put(out, u, Fraction(c, factorial(power + 1)))'),
    ('put(out, u, Fraction(c, factorial(power)))', 'put(out, u, Fraction(c * ((-1) ** power), factorial(power)))'),
    ('a = times(g(2, j), g(2, l))', 'a = times(g(2, j), g(2, j))'),
    ('b = times(g(i, 0), g(k, 1))', 'b = times(g(i, 1), g(k, 0))'),
    ('c = times(g(i, 1), g(k, 0))', 'c = times(g(i, 0), g(k, 1))'),
    ('h = int(j == l == 2)', 'h = int(j == l == 1)'),
    ('return (-1) ** inv', 'return 1 ** inv'),
    ('return (-1) ** inv', 'return (-1) ** (inv + 1)'),
    ('rows = tuple(a for a in I if a != j)', 'rows = tuple(a for a in I if a != i)'),
    ('cols = tuple(b for b in I if b != i)', 'cols = tuple(b for b in I if b != j)'),
    ('c = (-1) ** (i + j)', 'c = (-1) ** i'),
    ('put(out, (left, right), c)', 'put(out, (right, left), c)'),
    ('put(out, (u, v), x * y * e * f)', 'put(out, (v, u), x * y * e * f)'),
    ('put(p, a + b, c * d)', 'put(p, b + a, c * d)'),
    ('twice = lin((2, word[i, k]), (-1, mixed))', 'twice = lin((1, word[i, k]), (-1, mixed))'),
    ('u[i], u[j] = a, b', 'u[i], u[j] = b, a'),
    ('put(out, tuple(u), c * sign)', 'put(out, tuple(u), c)'),
    ('t = tuple(sorted((i, k)))', 't = (i, k)'),
    ('ad = comm(mat[i, j], mat[k, l])', 'ad = comm(mat[k, l], mat[i, j])'),
    ('rhs = lin(*[(1, star(mat[i, k], co[k, j])) for k in I])',
     'rhs = lin(*[(1, star(mat[k, i], co[k, j])) for k in I])'),
    ('rest = lin((1, U), (-1, det), (1, {lead: 1}))', 'rest = lin((-1, U), (-1, det), (1, {lead: 1}))'),
    ('put(right, (a, u, v), c * d)', 'put(right, (u, a, v), c * d)'),
    ('term = times(term, co[divmod(v, 3)])', 'term = times(term, co[divmod(v, 3)[::-1]])'),
]


def mutate():
    source = Path(__file__).read_bytes()
    interp = [sys.executable]
    if sys.flags.dont_write_bytecode:
        interp.append("-B")
    if sys.flags.no_site:
        interp.append("-S")
    interp.extend(["-O"] * sys.flags.optimize)
    flags = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    lines = source.decode("ascii").splitlines()
    with TemporaryDirectory() as folder:
        file = Path(folder).joinpath("probe.py")
        for old, new in MUTANTS:
            loc = [i for i, s in enumerate(lines) if s.strip() == old]
            eq(len(loc), 1, "mutation source unique")
            i = loc[0]
            changed = lines.copy()
            changed[i] = lines[i][:len(lines[i]) - len(lines[i].lstrip())] + new
            data = ("\n".join(changed) + "\n").encode("ascii")
            compile(data, "<mutation>", "exec")
            file.write_bytes(data)
            result = subprocess.run(interp + [str(file), "--child", repr(flags)], capture_output=True)
            eq(result.returncode, 67, "physical mutant survived or crashed: " + old + " -> " + new)
            eq(result.stderr, b"", "mutant stderr")
            eq(result.stdout.startswith(b"MATH: "), True, "mutant failure was mathematical")


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--child":
        f = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if repr(f) != sys.argv[2]:
            return 68
        try:
            verify()
        except Mismatch as exc:
            print("MATH:", exc)
            return 67
        return 0
    raw = Path(__file__).read_bytes()
    code = raw.decode("ascii")
    eq(b"\r" in raw or not raw.endswith(b"\n") or raw.startswith(b"#!"), False, "source form")
    eq(max(map(len, code.splitlines())) <= 115, True, "source width")
    for node in ast.walk(ast.parse(code)):
        eq(isinstance(node, (ast.Assert, ast.Div)), False, "forbidden syntax")
        if isinstance(node, ast.Constant):
            eq(isinstance(node.value, float), False, "float constant")
    verify()
    mutate()
    print("PASS: free words, dual volumes, 81 products, 729 triples, 9 polynomial commutators.")
    print("PASS: row/minor relations, determinant, both adjugates, counit, coproduct, antipode.")
    print("PASS: %d physical math mutants killed in fresh matching-mode interpreters." % len(MUTANTS))
    return 0


if __name__ == "__main__":
    sys.exit(main())
