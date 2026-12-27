"""Exact finite arithmetic and polynomial chart identities; not a proof checker for geometry."""
import ast
import hashlib
import itertools
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(test, label):
    if not test:
        raise ValueError("FAIL " + label)


def allowed(deg, a):
    if deg < 0:
        return a == 0
    if a < 2:
        return True
    dual = a + 6 - deg
    cliff = deg - 2 * (a - 1)  # @cliff
    return dual < 2 or cliff >= 3


def numerical():
    got = set()
    for d in range(7):
        for h in range(1, 8):
            for k in range(8):
                kd = d - 1  # @kd
                if not allowed(d, h) or not allowed(kd, k):
                    continue
                n = 7 - d + k  # @n
                m = 6 - d + h  # @m
                for rho in range(min(n, m) + 1):
                    r = m + k - rho  # @r
                    cap = 4  # @cap
                    if r <= cap:
                        got.add((d, h, k, n, m, rho, r))
    want = set()
    for d, hs, ks in [(0, (1,), (0,))] + [
            (d, (1,) if d < 5 else (1, 2), (0, 1) if d < 6 else (0, 1, 2)) for d in range(1, 7)]:
        for h, k, r in itertools.product(hs, ks, range(5)):
            n = 13 - d + 1 - 7 + k
            m = 12 - d + 1 - 7 + h
            rho = m + k - r
            if 0 <= rho <= m and rho <= n:
                want.add((d, h, k, n, m, rho, r))
    need(got == want, "windows")
    for d, h, k, n, m, rho, r in sorted(got):
        quotient = n - rho  # @quotient
        need(quotient == r + 1 - h, "columns")
        ambient = (7 - m) + (h - 1) + n  # @ambient
        need(ambient == 7 + k, "ambient")
        if k:
            relative = n - 1  # @relative
            weak = relative + 1 - k  # @weak
            moving = 6 - d  # @moving
            need(weak == 7 - d and weak - moving == 1, "margin")
        if k == 1:
            mixed_lb = max(0, n - m)  # @mixed
            need(mixed_lb == 2 - h, "mixed")
            if r == 1 and h == 2:
                need(rho == m == n and m >= 2, "one")
        if k == 2:
            need((d, n, m) == (6, 3, h), "two")
    detbound = 11 - 7 + 1 + 1  # @detbound
    projkernel = 10 - detbound - 1  # @projkernel
    need(projkernel + 6 == 9, "grass")
    return got


# Integer polynomials encoded by dictionaries of sorted monomial words.
def atom(w):
    return {"".join(sorted(w)): 1}


Z = {}
ONE = atom("")


def add(*ps):
    c = Counter()
    for p in ps:
        c.update(p)
    return {k: n for k, n in c.items() if n}


def mul(a, b):
    c = Counter()
    for v, i in a.items():
        for w, j in b.items():
            c["".join(sorted(v + w))] += i * j
    return {k: n for k, n in c.items() if n}


def neg(p):
    return {k: -n for k, n in p.items()}


def minors(mat):
    x, y = mat
    return [add(mul(x[i], y[j]), neg(mul(x[j], y[i]))) for i, j in itertools.combinations(range(len(x)), 2)]


def letters_gcd(xs):
    common = None
    for x in xs:
        if x:
            need(len(x) == 1, "monomial gcd precondition")
            k, c = next(iter(x.items()))
            need(abs(c) == 1, "primitive minor")
            word = Counter(k)
            common = word if common is None else common & word
    need(common is not None, "nonzero system")
    return "".join(sorted(common.elements()))


def rank_integer(rows):
    a = [list(r) for r in rows]
    piv = 0
    for j in range(len(a[0])):
        im = next((i for i in range(piv, len(a)) if a[i][j]), None)
        if im is None:
            continue
        a[piv], a[im] = a[im], a[piv]
        for i in range(piv + 1, len(a)):
            t = a[i][j]
            a[i] = [a[piv][j] * x - t * y for x, y in zip(a[i], a[piv])]
        piv += 1
    return piv


def sys_rank(ps):
    keys = sorted({m for p in ps for m in p})
    return rank_integer([[p.get(m, 0) for m in keys] for p in ps])


def local():
    v, w, a, b, c, t, e, z, lam = map(atom, "vwabctezl")
    free = ([v, w, Z, Z], [Z, Z, v, w])  # @free
    trace = ([v, w, Z], [Z, v, w])  # @trace
    simple = ([w, Z, Z], [Z, v, w])  # @simple
    excep = ([v, Z, Z], [ONE, v, w])  # @excep
    bad = ([v, w], [Z, v])  # @bad
    for mat, span, common, target in [
            (free, 3, "", ["", "vv", "vw", "vw", "ww", ""]),
            (trace, 3, "", ["vv", "vw", "ww"]),
            (simple, 2, "w", ["vw", "ww", ""]),
            (excep, 2, "v", ["vv", "vw", ""]),
            (bad, 1, "vv", ["vv"])]:
        ps = minors(mat)
        need(ps == [atom(x) if x else {} for x in target], "minors")
        need(sys_rank(ps) == span and letters_gcd(ps) == common, "minors")
    # Active projective directions. The symbolic lists above control every non-axis point;
    # these specializations distinguish rank zero from rank one at the axes and at the origin.
    for mat, wanted in [(free, [2, 2, 0]), (trace, [2, 2, 0]), (simple, [1, 2, 0]),
                        (excep, [2, 1, 1]), (bad, [2, 1, 0])]:
        ranks = []
        for x, y in [(1, 0), (0, 1), (0, 0)]:
            m0 = [[sum(c0 * x ** mon.count("v") * y ** mon.count("w") for mon, c0 in p.items())
                   for p in row] for row in mat]
            ranks.append(rank_integer(m0))
        need(ranks == wanted, "direction ranks")
    # Compare the exceptional smooth-row elimination with its exact factorization and restrictions.
    rhs = neg(add(mul(v, c), mul(w, e)))  # @rhs
    rem = mul(v, rhs)  # @rem
    need(rem == neg(add(atom("vvc"), atom("vwe"))), "eliminate")
    on_v = {m: i for m, i in rhs.items() if "v" not in m}
    need(on_v == neg(atom("we")), "eliminate")
    # Both projective charts; after elementary coordinate changes the component factors are distinct.
    first = (mul(t, a), add(b, mul(t, c)))  # @first
    second = (a, add(mul(t, b), c))  # @second
    need(first == (atom("at"), add(atom("b"), atom("ct"))), "charts")
    need(second == (atom("a"), add(atom("bt"), atom("c"))), "charts")
    repeated = mul(z, z)  # @repeated
    moving = mul(lam, mul(z, a))  # @movingrow
    need(moving == atom("alz") and repeated != atom("az"), "moving row")
    # The crepant second blowup: codimension two, two generic row multiplicities one.
    c2, o1, o2 = 2, 1, 1  # @secondcenter
    exc = o1 + o2 - (c2 - 1)  # @secondcoeff
    need(exc == 1, "crepant")
    # Injective 2x2 multiplication vs a shared pencil (the alternating tensor spans the kernel).
    A = [(1, 0, 0), (0, 1, 0), (0, 1, 0), (0, 0, 1)]  # @shared
    independent = [tuple(int(i == j) for j in range(4)) for i in range(4)]  # @distinct
    need(rank_integer(A) == 3 and rank_integer(independent) == 4, "pencil")
    rel = ((0, 1), (-1, 0))  # @tensor
    need(rank_integer(rel) == 2, "tensor")
    # A normalized six-product Petri tensor, with a single alternating relation, or with none.
    image = [tuple(int(i == j) for j in range(5)) for i in (0, 1, 2, 1, 3, 4)]  # @petri
    full = [tuple(int(i == j) for j in range(6)) for i in range(6)]  # @full
    need(rank_integer(image) == 5 and rank_integer(full) == 6, "petri")


def style(src):
    need(src.isascii() and b"\r" not in src and src.endswith(b"\n"), "encoding")
    need(not src.startswith(b"#!") and max(map(len, src.splitlines())) <= 115, "format")
    need(47 not in src, "slash")
    tree = ast.parse(src)
    need(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "syntax")
    need(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "float")


# Each change rewrites a tagged production assignment in a new on-disk program, not a test fixture.
CASES = [
    ("cliff", "deg - (a - 1)", "windows"), ("kd", "d", "windows"),
    ("n", "6 - d + k", "windows"), ("m", "7 - d + h", "windows"),
    ("r", "m + k + rho", "windows"), ("cap", "5", "windows"),
    ("quotient", "n", "columns"), ("ambient", "7 - m + h + n", "ambient"),
    ("relative", "n", "margin"), ("weak", "relative - k", "margin"), ("moving", "7 - d", "margin"),
    ("mixed", "max(0, n - m - 1)", "mixed"), ("detbound", "5", "grass"), ("projkernel", "10 - detbound", "grass"),
    ("free", "([v, w, Z, Z], [Z, Z, v, v])", "minors"), ("trace", "([v, w, Z], [Z, w, w])", "minors"),
    ("simple", "([v, Z, Z], [Z, v, w])", "minors"), ("excep", "([v, Z, Z], [ONE, v, v])", "minors"),
    ("bad", "([v, w], [Z, w])", "minors"), ("rhs", "neg(add(mul(v, c), mul(v, e)))", "eliminate"),
    ("rem", "mul(w, rhs)", "eliminate"), ("first", "(a, add(b, mul(t, c)))", "charts"),
    ("second", "(a, add(mul(t, b), b))", "charts"), ("repeated", "mul(z, a)", "moving row"),
    ("movingrow", "mul(lam, mul(z, z))", "moving row"), ("secondcenter", "3, 1, 1", "crepant"),
    ("secondcoeff", "o1 + o2 - c2", "crepant"), ("shared", "[(1, 0), (0, 1), (0, 1), (1, 0)]", "pencil"),
    ("distinct", "[(1, 0), (0, 1)]", "pencil"), ("tensor", "((0, 1), (0, 0))", "tensor"),
    ("petri", "[(1, 0), (0, 1)]", "petri"), ("full", "image", "petri"),
]


def mutations(src):
    lines = src.decode("ascii").splitlines()
    with tempfile.TemporaryDirectory() as td:
        path = pathlib.Path(td).joinpath("variant.py")
        for tag, replacement, expected in CASES:
            pos = [i for i, line in enumerate(lines) if line.endswith("  # @" + tag)]
            need(len(pos) == 1, "mutator anchor " + tag)
            i = pos[0]
            out = list(lines)
            out[i] = lines[i].split(" = ", 1)[0] + " = " + replacement
            body = ("\n".join(out) + "\n").encode("ascii")
            need(body != src, "nontrivial mutant")
            path.write_bytes(body)
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            run = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True, timeout=30)
            need(run.returncode == 2 and run.stderr == ("FAIL " + expected + "\n").encode("ascii"),
                 "mutator " + tag + " " + repr(run.stderr))
    print("physical mutants killed: %d%s%d" % (len(CASES), chr(47), len(CASES)))


def main():
    src = pathlib.Path(__file__).read_bytes()
    style(src)
    rows = numerical()
    local()
    counts = Counter((q[2]) for q in rows)
    print(chr(47).join(("degree", "h", "k windows:")), len({q[:3] for q in rows}))
    print("rank-refined windows: %d; k=0,1,2: %s" % (len(rows), [counts[i] for i in range(3)]))
    for d in range(7):
        print("d=%d: %s" % (d, sorted({(x[1], x[2]) for x in rows if x[0] == d})))
    print("normalized minor systems: " + chr(47).join("3322") + "; square-only negative control: 1")
    print("center margins: 7-d before movement; at least 1 afterwards")
    print("row digest:", hashlib.sha256(repr(sorted(rows)).encode("ascii")).hexdigest())
    if sys.argv[1:] == ["--mutate"]:
        mutations(src)
    else:
        need(len(sys.argv) == 1, "usage")


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        print(str(err), file=sys.stderr)
        sys.exit(2)
