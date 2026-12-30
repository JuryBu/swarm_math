"""Exact finite witnesses for a Lie-group referee audit (not a universal theorem prover)."""
import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


def streams():
    for f in (sys.stdout, sys.stderr):
        f.reconfigure(encoding="utf-8", errors="strict", newline="\n")


class Mismatch(Exception):
    pass


def ck(tag, result):
    if not result:
        raise Mismatch(tag)


def mat(n, fn):
    return tuple(tuple(fn(i, j) for j in range(n)) for i in range(n))


def eye(n):
    return mat(n, lambda i, j: int(i == j))


def tx(a):
    return tuple(zip(*a))


def mm(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(r, c)) for c in tx(b)) for r in a)


def lin(a, b, s=1):
    return mat(len(a), lambda i, j: a[i][j] + s * b[i][j])


def sc(s, a):
    return mat(len(a), lambda i, j: s * a[i][j])


def br(a, b):
    return lin(mm(a, b), mm(b, a), -1)


def block(a, b):
    return tuple(r + (0,) * len(b) for r in a) + tuple((0,) * len(a) + r for r in b)


def rank(a):
    a = [list(map(Q, row)) for row in a]
    pivot = 0
    for j in range(len(a[0])):
        k = next((i for i in range(pivot, len(a)) if a[i][j]), None)
        if k is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        inv = Q(1, a[pivot][j])
        a[pivot] = [v * inv for v in a[pivot]]
        for i in range(pivot + 1, len(a)):
            c = a[i][j]
            a[i] = [x - c * y for x, y in zip(a[i], a[pivot])]
        pivot += 1
    return pivot


def vec(a):
    return sum(a, ())


def tupleadd(u, v):
    return tuple(a + b for a, b in zip(u, v))


def times(k, v):
    return tuple(k * a for a in v)


def lift_equal(u, v):
    # Torus quarter-turn paths. Retract Sp to U, then use determinant winding.
    endpoint = all((a - b) % 4 == 0 for a, b in zip(u, v))
    winding = sum(u) == sum(v)
    return endpoint and winding


def analyze():
    j = ((0, -1), (1, 0))
    omega = block(sc(-1, j), sc(-1, j))
    z2 = sc(0, eye(2))
    j1, j2 = block(j, z2), block(z2, j)
    jj = lin(j1, j2)
    zz = sc(Q(1, 2), jj)
    ck("cone", mm(omega, jj) == eye(4))
    for x in (j1, j2):
        q = mm(omega, x)
        ck("face", q == tx(q) and rank(q) == 2 and mm(q, q) == q)
    # For each symmetric coordinate b, X=-Omega*b is a Hamiltonian basis vector.
    basis = []
    for i, k in itertools.combinations_with_replacement(range(4), 2):
        b = mat(4, lambda p, q: int((p, q) in ((i, k), (k, i))))
        basis.append(mm(sc(-1, omega), b))
    ck("basis", len(basis) == rank(tuple(vec(x) for x in basis)) == 10)
    for x in basis:
        ck("hamiltonian", lin(mm(tx(x), omega), mm(omega, x)) == sc(0, x))
        first = br(zz, x)
        third = br(zz, br(zz, first))
        ck("frequency", third == sc(-1, first))
    ck("positive-z", mm(omega, zz) == sc(Q(1, 2), eye(4)))
    ck("multiplicity", rank(tuple(vec(br(zz, x)) for x in basis)) == 6)
    swap = mat(4, lambda a, b: int((a + 2) % 4 == b))
    ck("interchange", mm(mm(swap, j1), tx(swap)) == j2 and mm(mm(tx(swap), omega), swap) == omega)
    p1 = (2, 0)
    p2 = (0, 2)
    c = tupleadd(p1, p2)
    half = (1, 0)
    ck("half", lift_equal(times(2, half), p1))
    ck("deck", lift_equal(times(2, p1), times(2, p2)) and not lift_equal(times(2, p1), (0, 0)))
    ck("center", c == (2, 2) and lift_equal(c, tupleadd(p2, p1)))
    ck("endpoint", not lift_equal(p1, p2))
    ck("weight", not lift_equal((4, 0), (4, 4)))
    ck("negative", lift_equal((-4, 0), (0, -4)) and not lift_equal((4, 0), (0, -4)))
    ck("boundary-log", lift_equal((8, 0), times(2, c)))
    s = block(sc(-1, eye(2)), eye(2))
    a = block(j, eye(2))
    h = block(z2, ((1, 0), (0, -1)))
    e = block(z2, ((0, 1), (0, 0)))
    ck("split", br(h, e) == sc(2, e) and mm(mm(s, h), s) == h)
    ck("noncentral", any(br(s, x) != sc(0, s) for x in basis) and mm(s, s) == eye(4))
    # The geometric fixed dimension can exceed the minimum: here it is 3+3.
    ck("fixed6", 10 - rank(tuple(vec(br(s, x)) for x in basis)) == 6)
    for r in (1, 2, 3, 7, 16, 103, 1009):
        d = block(((r, 0), (0, Q(1, r))), eye(2))
        di = block(((Q(1, r), 0), (0, r)), eye(2))
        v = mm(mm(d, a), di)
        ck("squeeze-sympl", mm(mm(tx(d), omega), d) == omega and mm(d, di) == eye(4))
        ck("root", mm(v, v) == s)
        vi = mm(mm(sc(-1, omega), tx(v)), omega)
        ck("interval", mm(vi, s) == v and mm(s, vi) == v)
        ck("quotient", mm(mm(d, s), di) == s)
        ck("growth", v[0][1] == -(r ** 2) and v[1][0] == Q(1, r ** 2))
    # Nonexponential diagonal SL(2,R) with two distinct simple negative eigenvalues.
    # Any real logarithm would commute with the diagonal and hence itself be real diagonal.
    split = ((-2, 0), (0, Q(-1, 2)))
    sl = (((1, 0), (0, -1)), ((0, 1), (0, 0)), ((0, 0), (1, 0)))
    ck("nonexp", 3 - rank(tuple(vec(br(split, x)) for x in sl)) == 1 and br(sl[0], sl[1]) == sc(2, sl[1]))
    # Heisenberg adjoint matrix minus Id: nonzero last row (-y,x,0).
    # The unique central direction and the logarithm give nullity at least two.
    for x, y in itertools.product(range(-3, 4), repeat=2):
        change = ((0, 0, 0), (0, 0, 0), (-y, x, 0))
        ck("nil", 3 - rank(change) == (2 if x or y else 3))
        ck("direction", sum(a * b for a, b in zip(change[-1], (x, y, 0))) == 0)
    # ax+b and its product with a central line: Ad(a,b) maps H -> H-bE, E -> aE.
    for u, b in itertools.product((Q(1, 2), 1, 2, 5), range(-2, 3)):
        delta = ((0, 0, 0), (-b, u - 1, 0), (0, 0, 0))
        ck("affine", 3 - rank(delta) == (3 if (u, b) == (1, 0) else 2))
    # Outer hyperbolic Heisenberg automorphism: fixed center alone; not a counterexample.
    outer = ((2, 0, 0), (0, Q(1, 2), 0), (0, 0, 1))
    ck("outer", outer[0][0] * outer[1][1] == outer[2][2] and 3 - rank(lin(outer, eye(3), -1)) == 1)
    # For a generic Heisenberg inner automorphism all eigenvalues are 1, nullity is just 2.
    n = ((0, 0, 0), (0, 0, 0), (-2, 1, 0))
    ck("geometric", rank(n) == 1 and mm(n, n) == sc(0, eye(3)))
    return "PASS basis=10 squeeze=7 heisenberg=49 affine=20 cover=quarter-turns outer=1"


# Each tuple specifies a unique full source line and its physical replacement.
# Padding is taken from the source, not embedded in the search keys.
MUTANTS = (
    ("omega = block(sc(-1, j), sc(-1, j))", "omega = block(j, j)", "cone"),
    ("j1, j2 = block(j, z2), block(z2, j)", "j1, j2 = block(j, j), block(z2, j)", "cone"),
    ("zz = sc(Q(1, 2), jj)", "zz = jj", "frequency"),
    ("zz = sc(Q(1, 2), jj)", "zz = sc(Q(1, 4), jj)", "frequency"),
    ("zz = sc(Q(1, 2), jj)", "zz = sc(Q(-1, 2), jj)", "positive-z"),
    ("basis.append(mm(sc(-1, omega), b))", "basis.append(b)", "hamiltonian"),
    ("swap = mat(4, lambda a, b: int((a + 2) % 4 == b))", "swap = eye(4)", "interchange"),
    ("p1 = (2, 0)", "p1 = (4, 0)", "half"),
    ("p2 = (0, 2)", "p2 = (0, -2)", "deck"),
    ("c = tupleadd(p1, p2)", "c = times(2, tupleadd(p1, p2))", "center"),
    ("half = (1, 0)", "half = (0, 1)", "half"),
    ("return endpoint and winding", "return endpoint", "deck"),
    ("return endpoint and winding", "return winding", "endpoint"),
    ("winding = sum(u) == sum(v)", "winding = abs(sum(u)) == abs(sum(v))", "negative"),
    ("s = block(sc(-1, eye(2)), eye(2))", "s = sc(-1, eye(4))", "noncentral"),
    ("a = block(j, eye(2))", "a = block(j, j)", "root"),
    ("h = block(z2, ((1, 0), (0, -1)))", "h = block(z2, eye(2))", "split"),
    ("e = block(z2, ((0, 1), (0, 0)))", "e = block(z2, ((0, 0), (1, 0)))", "split"),
    ("d = block(((r, 0), (0, Q(1, r))), eye(2))", "d = block(((r, 0), (0, r)), eye(2))", "squeeze-sympl"),
    ("v = mm(mm(d, a), di)", "v = mm(mm(di, a), d)", "growth"),
    ("v = mm(mm(d, a), di)", "v = a", "growth"),
    ("split = ((-2, 0), (0, Q(-1, 2)))", "split = sc(-1, eye(2))", "nonexp"),
    ("vi = mm(mm(sc(-1, omega), tx(v)), omega)", "vi = v", "interval"),
    ("n = ((0, 0, 0), (0, 0, 0), (-2, 1, 0))", "n = eye(3)", "geometric"),
    ("outer = ((2, 0, 0), (0, Q(1, 2), 0), (0, 0, 1))", "outer = eye(3)", "outer"),
    ("change = ((0, 0, 0), (0, 0, 0), (-y, x, 0))", "change = ((0, 0, 0), (0, 0, 0), (y, x, 0))", "direction"),
    ("delta = ((0, 0, 0), (-b, u - 1, 0), (0, 0, 0))", "delta = ((0, 0, 0), (-b, u, 0), (0, 0, 0))", "affine"),
)


def mutate(src):
    lines = src.splitlines()
    with tempfile.TemporaryDirectory() as td:
        fn = pathlib.Path(td).joinpath("variant.py")
        for old, new, tag in MUTANTS:
            hits = [i for i, ln in enumerate(lines) if ln.lstrip() == old]
            ck("anchor", len(hits) == 1)
            i, = hits
            changed = lines[:]
            changed[i] = lines[i][:-len(old)] + new
            fn.write_bytes(("\n".join(changed) + "\n").encode("ascii"))
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            result = subprocess.run(args + [str(fn), "--probe"], capture_output=True, check=False)
            ck("mutation:" + tag, (result.returncode, result.stdout, result.stderr) ==
               (7, ("FAIL " + tag + "\n").encode("ascii"), b""))
    return "MUTANTS killed=%d total=%d" % (len(MUTANTS), len(MUTANTS))


def main():
    args = sys.argv[1:]
    if args not in ([], ["--probe"], ["--mutate"]):
        return 2
    result = analyze()
    if args != ["--probe"]:
        raw = pathlib.Path(__file__).read_bytes()
        src = raw.decode("ascii")
        ck("lf", "\r" not in src and src.endswith("\n") and not src.startswith("#!"))
        ck("width", max(map(len, src.splitlines())) <= 115)
        ck("ast", not any(isinstance(n, (ast.Assert, ast.Div)) or
                          (isinstance(n, ast.Constant) and type(n.value).__name__ == "flo" + "at")
                          for n in ast.walk(ast.parse(src))))
        print(result)
        if args:
            print(mutate(src))
    return 0


if __name__ == "__main__":
    streams()
    try:
        code = main()
    except Mismatch as exc:
        print("FAIL " + str(exc))
        code = 7
    sys.exit(code)
