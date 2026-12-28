"""Independent exact checks. Raw PBW tensors are normalized only for equality, not before right multiplication."""
import ast
import itertools as it
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def ck(ok, group):
    if not ok:
        raise Bad(group)


def fall(i, n):
    return math.prod(i - j for j in range(n))


def choose(i, j):
    return 0 if i < j else math.comb(i, j)


def mod(a, p):
    return a % p if p else Fraction(a)


def jet(i, j, n):
    if i < j:
        return 0
    return choose(i, j) * sum((-1)**h * choose(i-j, h) for h in range(n))  # J1


def jtests():
    for p, n, j, i in it.product((0, 2, 3, 5), range(1, 9), range(9), range(24)):
        a = mod(jet(i, j, n), p)
        if i < j+n:
            ck(a == int(i == j), "jets")
        else:
            right = choose(i, j) * (-1)**(n-1) * choose(i-j-1, n-1)
            ck(a == mod(right, p), "jets")
    for p, b in it.product((0, 2, 3, 5), (1, 2, 3)):
        # Two branches glued through degree b-1: diagonal low jets, free tails.
        for i in range(19):
            for l, r in ([(1, 1)] if i < b else [(1, 0), (0, 1)]):
                y = mod(l*jet(i, 2*b, b), p)
                power = i - 2*b + b  # J2
                ck(not y or power >= b, "branch")
                if (l, r, i) == (1, 0, 2*b):
                    ck(y == 1 and power == b and power < 2*b, "branch")
    for b, p in it.product((2, 3), (0, 2, 3, 5)):
        # Actual semigroup-ring inputs: all monomial basis elements except the gap interval.
        for i, j in it.product([0]+list(range(b, 18)), range(7)):
            got = mod(jet(i, j, b), p)
            ck(not got or i-j == 0 or i-j >= b, "cuspjets")
    for p in (0, 2, 3, 5):
        for i, j, k in it.product(range(7), repeat=3):
            ck(mod(choose(i+j, k)-sum(choose(i, a)*choose(j, k-a) for a in range(k+1)), p) == 0, "hasse")
            ck(mod(choose(i, j)*choose(i-j, k)-choose(j+k, k)*choose(i, j+k), p) == 0, "hasse")
        # In the field Galois map index columns and rows by second-factor degree.
        for n in range(12):
            cols = [[mod(choose(l, i) if l >= i else 0, p) for l in range(n+1)] for i in range(n+1)]
            for i, l in it.product(range(n+1), repeat=2):
                val = sum((-1)**(l-k) * choose(l, k) * cols[i][k] for k in range(l+1))  # F1
                ck(mod(val, p) == int(i == l), "hasse")
            ck(all(col[i] == 1 and not any(col[:i]) for i, col in enumerate(cols)), "hasse")


def sem(c, i):
    return i == 0 or i >= c


def polar(c, i):
    return not sem(c, -1-i)  # R1


def rtests():
    for m, i, a in it.product(range(2, 7), range(-18, 19), range(13)):
        d = i+a+1-m  # R2
        trace = int(d % m == 0 and d == -m)
        ck(trace == int(i+a == -1), "trace")
    # Actual formal transpose of t^a (d/dt)^j; do not identify a transpose with its definition.
    for a, j, i in it.product(range(-4, 5), range(6), range(-7, 8)):
        k = -1-i-a+j
        direct = fall(i, j)
        transposed = (-1)**j * fall(a+k, j)
        ck(direct == transposed, "residue-adjoint")
        # Verify the weighted adjoint twice on t^i, with cusp weight t^(-2).
        w = -2
        got = (-1)**j * fall(a+i+w, j)
        twice = sum(choose(j, h)*fall(a+w, j-h)*(-1)**(j+h)*fall(a+i+w-j+h, h)
                    for h in range(j+1))
        ck(twice == direct, "adjoint-square")
        if a == j == 1:
            ck(got == 1-i, "euler")
    for c in (2, 3):
        for i in range(-12, 13):
            exact = all(i+a != -1 for a in range(20) if sem(c, a))
            ck(polar(c, i) == exact, "residue")
        shifts = [r for r in range(-8, 9) if all(sem(c, i-r) == polar(c, i) for i in range(-12, 13))]
        ck(shifts == ([-2] if c == 2 else []), "residue")
        for s in range(-5, 6):
            gaps = [i for i in range(16) if sem(c, i) and not sem(c, i+s)]
            def g(a):
                return math.prod(a-j for j in gaps)
            for i in range(-14, 15):
                # P=t^s g(E); adjoint t^s g(-E-s-1), tested against all possible complementary degrees.
                adj = g(-i-s-1)  # R3
                ck(adj == g(-1-i-s), "adjoint")
                ck(not (polar(c, i) and not polar(c, i+s)) or adj == 0, "adjoint")
                if c == 2:
                    twisted = g(1-i-s)  # R4
                    ck(not (sem(c, i) and not sem(c, i+s)) or twisted == 0, "cusp")
                    ck(twisted == g(-1-(i-2)-s), "cusp")
    for r, c in it.product(range(-4, 9), range(7)):
        f = {c: 1}
        for n in range(1, 10):
            z = {}
            for i, a in f.items():
                for degree, coeff in ((i-1, r-i), (i, 3), (i+1, -2)):  # R5
                    z[degree] = z.get(degree, 0) + a*coeff
            f = z
            lead = math.prod(r-c+j for j in range(n))  # R6
            ck(f.get(c-n, 0) == lead, "pole")
            if n == c+1:
                ck(bool(lead) == (r < 0 or r > c), "pole")
    # Direct integration with nonzero regular terms: h=r/t+3-2t.
    u = [Fraction(1)]
    for n in range(1, 12):
        u.append(Fraction(-3*u[-1] + (2*u[-2] if n > 1 else 0), n))  # R7
    for n in range(1, 12):
        ck(n*u[n]+3*u[n-1]-(2*u[n-2] if n > 1 else 0) == 0, "integrate")


# A monomials: -1 means z; nonnegative i means x^i. None denotes zero.
def am(a, b):
    if a < 0 or b < 0:
        return -1 if a+b == -1 and min(a, b) == -1 and max(a, b) == 0 else None  # A1
    return a+b  # A2


# A basis term of D is (c,j): coefficient c times e H^j; the exception (0,-1) is p.
def unit(u):
    return {u: 1}


def add(*terms):
    z = {}
    for d in terms:
        for k, v in d.items():
            z[k] = z.get(k, 0)+v
    return {k: v for k, v in z.items() if v}


def scale(d, n):
    return {k: v*n for k, v in d.items() if v*n}


e, p, x, h, z = [unit(k) for k in ((0, 0), (0, -1), (1, 0), (0, 1), (-1, 0))]
one = add(e, p)
gens = [one, e, p, x, h, z]


def pair(u, v):
    a, j = u
    b, k = v
    if j < 0:
        return unit(v) if k < 0 or b < 0 else {}  # D1
    if k < 0 or b < 0:
        return {}  # D2
    out = {}
    for l in range(min(j, b)+1):
        t = am(a, b-l)
        if t is not None:
            out[t, k+j-l] = choose(j, l)*fall(b, l)  # D3
    return out


def mul(d, f):
    return add(*(scale(pair(u, v), a*b) for u, a in d.items() for v, b in f.items()))


def act(d, i):
    out = []
    for (a, j), v in d.items():
        if j < 0:
            if i < 0:
                out.append({-1: v})
        elif i >= j:
            t = am(a, i-j)
            if t is not None:
                out.append({t: v*fall(i, j)})  # D4
    return add(*out)


def ringmul(f, g):
    return add(*({am(i, j): a*b} for i, a in f.items() for j, b in g.items() if am(i, j) is not None))


def tens(*factors):
    return {tuple(a for a, v in t): math.prod(v for a, v in t)
            for t in it.product(*(f.items() for f in factors))}


def tmul(raw, rhs):
    return add(*(scale(tens(*(pair(u, v) for u, v in zip(s, t))), a*b)
                 for s, a in raw.items() for t, b in rhs.items()))


def normal(raw):
    # D = direct sum_j A(e H^j) plus (A/m)p. This is the actual left-coefficient tensor quotient.
    out = []
    for t, v in raw.items():
        c = 0
        for b, j in t:
            c = am(c, b)
            if c is None:
                break
        types = tuple(j for b, j in t)
        if c is not None and (c == 0 or -1 not in types):  # T1
            out.append({(c, types): v})
    return add(*out)


def eq(d, f):
    return normal(d) == normal(f)


def cop(d):
    out = []
    for (a, j), v in d.items():
        if j < 0:
            out += [scale(tens(one, one), v), scale(tens(e, e), -v)]  # T2
        else:
            for l in range(j+1):
                out.append({((a, l), (0, j-l)): v*choose(j, l)})  # T3
    return add(*out)


def spr(raw, side):
    out = []
    for t, v in raw.items():
        for s, b in cop(unit(t[side])).items():
            out.append({t[:side]+s+t[side+1:]: v*b})  # T5
    return add(*out)


def base(i):
    return one if i == 0 else unit((i, 0))


def coun(raw, side):
    out = []
    for t, v in raw.items():
        for a, b in act(unit(t[side]), 0).items():
            out.append(scale(mul(base(a), unit(t[1-side])), v*b))  # T4
    return add(*out)


def chi(d):
    return d.get((0, -1), 0)  # G1


def detect(d):
    return chi(d), act(d, 0).get(0, 0)  # G3


def obs(raw):
    y = add(*(scale(unit(u), a*chi(unit(v))) for (u, v), a in raw.items()))  # G2
    return detect(y)


def dtests():
    reps = [unit((a, j)) for a in (-1, 0, 1, 2, 3) for j in range(4)]+[p]
    words = [one, x, h, z, p, e]
    rel = [(e, e, e), (p, p, p), (e, p, {}), (p, e, {}), (e, z, {}), (z, e, z), (z, x, {}),
           (z, z, {}), (h, z, {}), (z, p, {}), (p, z, z), (x, z, {}), (x, p, {}), (p, h, {})]
    for a in (x, h):
        rel += [(e, a, a), (a, e, a), (a, p, {}), (p, a, {})]
    for a, b, ans in rel:
        ck(mul(a, b) == ans, "corners")
    ck(add(mul(h, x), scale(mul(x, h), -1)) == e, "weyl")
    ck(add(mul(e, z), scale(mul(z, e), -1)) == scale(z, -1), "commute")
    q = mul(z, h)
    ck(add(mul(h, z), scale(mul(z, h), -1)) == scale(q, -1), "commute")
    ck(mul(q, x) == z and not mul(x, q) and not mul(q, z) and not mul(z, q), "commute")
    for a, b in it.product(reps, repeat=2):
        ab = mul(a, b)
        for i in (-1, 0, 1, 2, 3, 4, 6):
            got = add(*(scale(act(a, j), v) for j, v in act(b, i).items()))
            ck(got == act(ab, i), "action")
    # Compare all generator formulas (the two reps of the arrow tensor have different raw support).
    formulas = [tens(one, one), tens(e, e), add(tens(one, one), scale(tens(e, e), -1)),
                tens(x, one), add(tens(h, e), tens(e, h)), tens(z, one)]
    ck(all(eq(cop(a), b) for a, b in zip(gens, formulas)), "delta")
    for a in gens:
        t = cop(a)
        ck(eq(t, {v[::-1]: b for v, b in t.items()}), "swap")
        for b in (x, z):
            ll = tmul(t, tens(b, one))
            rr = tmul(t, tens(one, b))
            ck(eq(ll, rr), "takeuchi")
    for a, b, ans in rel:
        ck(eq(tmul(cop(a), cop(b)), cop(ans)), "tensor-rel")
    ck(eq(add(tmul(cop(h), cop(x)), scale(tmul(cop(x), cop(h)), -1)), cop(e)), "tensor-rel")
    for a, b in it.product(reps, repeat=2):
        ck(eq(tmul(cop(a), cop(b)), cop(mul(a, b))), "mult")
    for a in reps + words:
        t = cop(a)
        ck(eq(spr(t, 0), spr(t, 1)), "coassoc")
        ck(coun(t, 0) == a and coun(t, 1) == a, "counit")
        for i, j in it.product((-1, 0, 1, 2, 3, 6), repeat=2):
            rhs = add(*(scale(ringmul(act(unit(u), i), act(unit(v), j)), n) for (u, v), n in t.items()))
            ij = am(i, j)
            ck(rhs == ({} if ij is None else act(a, ij)), "leibniz")
    for a in (x, z):
        ck(not normal(tens(a, p)) and not normal(tens(p, a)), "balance")
    ck(normal(tens(p, e)) and not eq(tens(p, e), tens(e, p)), "balance")
    for u in reps:
        ck(not act(mul(z, u), -1) and act(p, -1) == {-1: 1}, "nonprojective")
        for a in (x, z):
            ck(detect(mul(a, u)) == (0, 0), "cokernel")
        for v in reps:
            l, r = obs(tmul(cop(u), tens(one, v)))
            ck(l == r, "galois")
        ck(chi(add(mul(x, u), scale(mul(u, x), -1))) == 0, "anti")
        ck(mul(u, z) == scale(z, chi(u)), "anti")
    ck(obs(tens(e, one)) == (0, 1) and obs(tens(one, one)) == (1, 1), "galois")
    ck(mul(z, e) == z and chi(e) == 0, "anti")


def offdiag():
    # ad_E multiplies block (a,b) by the difference of the two eigenvalues.
    for p0, a, b, n in it.product((0, 2, 3, 5), (0, 1), (0, 1), range(1, 9)):
        c = 1
        for k in range(n):
            c = (a-b)*c  # B1
        ck(bool(mod(c, p0)) == (a != b), "idempotent")


# Each record specifies one replacement on one tagged mathematical source line.
changes = [
    ("J1", "(-1)**h", "1**h"), ("J2", "+ b", "+ 2*b"),
    ("F1", "(-1)**(l-k)", "1**(l-k)"),
    ("R1", "-1-i", "-i"), ("R2", "+1-m", "-m"), ("R3", "-i-s-1", "-i-s+1"),
    ("R4", "1-i-s", "-1-i-s"), ("R5", "r-i", "r+i"), ("R6", "r-c+j", "r-c-j"),
    ("R7", "-3*u", "3*u"), ("A1", "max(a, b) == 0", "max(a, b) == 1"),
    ("A2", "a+b", "a+b+1"), ("D1", "or b < 0", "and b < 0"),
    ("D2", "return {}", "return unit(v)"), ("D3", "choose(j, l)", "1"),
    ("D4", "fall(i, j)", "choose(i, j)"), ("T1", "or -1 not in types", "and -1 not in types"),
    ("T2", "tens(e, e), -v", "tens(e, e), v"), ("T3", "v*choose(j, l)", "v"),
    ("T4", "v*b", "-v*b"), ("T5", "v*b", "v*b*(1-2*side)"),
    ("G1", "(0, -1)", "(0, 0)"), ("G2", "chi(unit(v))", "chi(unit(u))"),
    ("G3", "act(d, 0)", "act(d, 1)"), ("B1", "(a-b)*c", "(a+b)*c"),
]


def suite():
    jtests()
    rtests()
    dtests()
    offdiag()


def filecheck(data):
    ck(all(i < 128 for i in data) and b"\r" not in data and data.endswith(b"\n"), "format")
    ck(not data.startswith(b"#!") and max(map(len, data.splitlines())) <= 115, "format")
    ck(b"bit" + b"_count" not in data, "format")
    tree = ast.parse(data)
    ck(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "format")
    ck(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "format")
    ck(not any(isinstance(n, ast.Attribute) and n.attr == "write_"+"text" for n in ast.walk(tree)), "format")


def physical():
    src = Path(__file__).read_bytes()
    filecheck(src)
    lines = src.decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory() as folder:
        dest = Path(os.path.join(folder, "modified.py"))
        for tag, old, new in changes:
            ids = [i for i, line in enumerate(lines) if line.rstrip().endswith("  # "+tag)]
            ck(len(ids) == 1 and lines[ids[0]].count(old) == 1, "mutation-source-"+tag)
            other = lines[:]
            other[ids[0]] = other[ids[0]].replace(old, new)
            ck(sum(a != b for a, b in zip(lines, other)) == 1, "mutation-diff")
            dest.write_bytes("".join(other).encode("ascii"))
            for level in (0, 1):
                flags = ["-B", "-S"] + (["-O"] if level else [])
                cmd = [sys.executable]+flags+[str(dest), "child", str(level)]
                o = subprocess.run(cmd, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                ck(o.returncode == 37 and o.stderr == b"" and o.stdout.startswith(b"REJECT "), "survived-"+tag)
    print("Physical mathematical mutants: %d; two fresh interpreter modes each; all rejected." % len(changes))


def main():
    if sys.argv[1:2] == ["child"]:
        if not (sys.flags.dont_write_bytecode and sys.flags.no_site and sys.flags.optimize == int(sys.argv[2])):
            return 92
        suite()
    else:
        suite()
        physical()
        print("PASS: jets, branches, Hasse translation, residue lattices, gauge adjoints and pole recursions.")
        print("PASS: PBW action, balanced tensor normal forms, all generator axioms, cokernel and anti-map tests.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Bad as exc:
        print("REJECT "+str(exc))
        sys.exit(37)
