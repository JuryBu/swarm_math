"""Exact companion; no external dependencies. Run with --mutate for source controls."""
import ast
import hashlib
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class AuditError(Exception):
    pass


def check(ok, name):
    if not ok:
        raise AuditError(name)


def words(q, generators, budget):
    seen = {0}
    for _ in range(budget):
        seen = {(x + g) % q for x in seen for g in (0,) + tuple(generators)}
    return seen


def restricted(q, generators, budget):
    return {sum(t) % q for j in range(min(len(generators), budget) + 1)
            for t in itertools.combinations(generators, j)}


def diameter(q, gs):
    for j in range(q):
        if len(words(q, gs, j)) == q:
            return j
    raise AuditError("non-generating example")


def canonical_off_tail(q, raw_elems):
    # Absorb any element congruent to 0 mod q (including negative multiples) into the edited tail.
    return tuple(x % q for x in raw_elems if x % q != 0)


def finite_lift(q, gs, r):
    threshold = max(sum(gs) + q * r * (r + 1) // 2, r * max(gs) + 1)
    end = threshold + 4 * q
    elems = tuple(sorted(set(range(0, end + 1, q)) | set(gs)))
    layers = [1] + [0] * r
    for x in elems:
        for j in range(r, 0, -1):
            layers[j] |= layers[j - 1] << x
    ordinary = 1
    for _ in range(r):
        prev = ordinary
        ordinary = 0
        for x in elems:
            ordinary |= prev << x
    target = restricted(q, gs, r - 1)
    for n in range(threshold, end + 1):
        check((ordinary >> n) & 1, "ordinary lifted integer")
        check(bool((layers[r] >> n) & 1) == (n % q in target), "distinct lifted integer")


def small():
    gs = (1, 4)
    check(words(5, gs, 1) == {0, 1, 4}, "centered single-step ball")
    check(diameter(5, gs) == 2, "five exact radius")
    check(restricted(5, gs, 2) == {0, 1, 4}, "five distinct residues")
    finite_lift(5, gs, 3)
    finite_lift(25, (1, 24, 7, 18), 4)
    check(restricted(6, (1, 3, 4), 2) == {0, 1, 3, 4, 5}, "truncation")
    check(2 in restricted(6, (1, 3, 4), 3), "released budget")
    # Signed/tail-absorbed check: {-5, 5, 1, 4} mod 5 has canonical off-tail size 2, not 3 or 4.
    off = canonical_off_tail(5, (-5, 5, 1, 4))
    check(off == (1, 4) and len(restricted(5, off, 2)) == 3, "signed off-tail normalization")
    # Mod-6 double-root check: both 1 and 4 double to hole 2, yielding 1 distinct hole.
    check(words(6, (1, 3, 4), 2) == set(range(6)), "mod6 full cover")
    check(set(range(6)) - restricted(6, (1, 3, 4), 2) == {2}, "mod6 single hole")
    # Multiplicity saturation check: duplicating 1 mod 5 restores 2 and breaks 3/5 equality.
    check(restricted(5, (1, 1, 4), 2) == {0, 1, 2, 4}, "duplicate label destroys equality")


def interval(n):
    best = ()

    def visit(chosen, pool):
        nonlocal best
        if len(chosen) > len(best):
            best = chosen
        while len(chosen) + bin(pool).count("1") > len(best):
            bit = pool & -pool
            pool -= bit
            v = bit.bit_length() - 1
            tail = pool
            for a in chosen:
                tail &= ~(1 << (2 * v - a))
            visit(chosen + (v,), tail)

    visit((), (1 << n) - 1)
    return best


def center_max(q):
    best = 0

    def visit(b, holes, start):
        nonlocal best
        best = max(best, len(b))
        for v in range(start, q):
            if len(b) + q - v <= best:
                break
            w = 2 * v % q
            if not w or w in b or w in holes or v in holes:
                continue
            if any((a + c) % q == w for a, c in itertools.combinations(b, 2)):
                continue
            if any((a + v) % q in holes for a in b):
                continue
            visit(b + (v,), holes | {w}, v + 1)

    visit((), set(), 1)
    return best


def centers():
    b = interval(28)
    check(len(b) == 11, "interval maximum")
    check(not any(2 * v == u + w for u, v, w in itertools.combinations(b, 3)), "interval witness")
    expected = (0, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 6, 5, 6, 6, 6, 6, 6, 6, 7)
    actual = tuple(center_max(q) for q in range(2, 28))
    check(actual == expected, "small center maxima")
    check([q for q, e in enumerate(actual, 2) if 5 * e >= 2 * q] == [5], "only five")
    check(11 * 5 < 28 * 2, "window strictness")
    check({s for s in itertools.combinations(range(1, 5), 2)
           if len(words(5, s, 2)) == 5 and len(restricted(5, s, 2)) == 3}
          == {(1, 4), (2, 3)}, "equality examples")


def lee_q(s):
    return 2 * s * s + 2 * s + 1


def lee():
    for r in range(4, 32):
        s = r - 1
        q = lee_q(s)
        w = 2 * s + 1
        gs = (1, q - 1, w, q - w)
        ball = {(x + w * y) % q for x in range(-s, s + 1)
                for y in range(-s + abs(x), s - abs(x) + 1)}
        check(len(ball) == q, "Lee ball coverage")
        check(len(words(q, gs, s - 1)) == 2 * s * s - 2 * s + 1, "Lee minimality")
        check(len(words(q, gs, s)) == q, "Lee word coverage")
        check(len(restricted(q, gs, s)) == 9, "Lee distinct nine")
        check(9 * (2 * r - 1) < 3 * q and 3 * r < 2 * (2 * r - 1), "Lee trivial comparison")
        check((81 * 4 ** r < 2 ** 20 * r ** 5 * q * q) == (r < 30), "Lee Hong crossover")
    check(4 * 30 ** 5 * lee_q(29) ** 2 > 31 ** 5 * lee_q(30) ** 2, "Lee monotonic seed")


def products():
    for hs in ((1, 1), (2, 2), (1, 3, 2), (2, 2, 1), (3, 3, 2)):
        stride = 1
        gs = []
        for h in hs:
            gs.extend((stride, -stride))
            stride *= 2 * h + 1
        check(diameter(stride, gs) == sum(hs), "balanced digit radius")
        check(len(restricted(stride, gs, sum(hs))) == 3 ** len(hs), "balanced digit residues")
    gs = tuple(x for x in range(30) if (x % 6, x % 5) in {(1, 0), (3, 0), (4, 0), (0, 1), (0, 4)})
    check(diameter(30, gs) == 4, "CRT radius sum")
    rr = restricted(30, gs, 4)
    check(any((v % 6, v % 5) == (2, 0) for v in rr), "CRT local budget failure")
    check(len(rr) > 5 * 3, "CRT naive product false")


def translates(p, a, t):
    return {(x + t) % p for x in a}


def padding(p, js, m):
    q = m * p
    gs = {m * x for x in js} | {1}
    return q, gs


def param(r):
    ell = 0
    while 3 ** ell < 2 * r:
        ell += 1
    k = r - 1 - ell
    return k, ell


def amplification():
    p, k = 5, 2
    cs = [(a, b) for a in range(k + 1) for b in range(k + 1 - a)]
    m = math.comb(2 * k, k)
    tally = 0
    for u, v in itertools.product(range(p), repeat=2):
        fiber = [(a * u + b * v) % p for a, b in cs]
        tally += sum(fiber.count(x) ** 2 for x in range(p))
    check(tally == p * p * m + p * m * (m - 1), "pair collision identity")
    for code in range(1 << p):
        a = {i for i in range(p) if (code >> i) & 1}
        total = sum(p - len(a | translates(p, a, u) | translates(p, a, v))
                    for u, v in itertools.product(range(p), repeat=2))
        check(total == (p - len(a)) ** 3, "ternary averaging")
    for mod, js in ((5, (1,)), (7, (1, 2)), (11, (1, 4))):
        d = diameter(mod, js)
        for mul in (1, 2, 3, 4):
            q, gs = padding(mod, js, mul)
            check(diameter(q, gs) == d + mul - 1, "exact order padding")
            check(len(restricted(q, tuple(gs), d + mul - 1)) * mod <= 2 ** len(js) * q, "padding cost")
    for r in range(4, 401):
        k, ell = param(r)
        check(k >= 1 and k + ell == r - 1, "order allocation")
        check(3 ** (ell - 1) < 2 * r <= 3 ** ell, "ceiling power")
        m = math.comb(2 * k, k)
        check(16 ** k <= 4 * k * m * m, "central binomial")
        num = 2 ** (k + 2 * ell + 1)
        check(num ** 2 * 4 ** r < 2 ** 20 * r ** 5 * m * m, "strict Hong comparison")
        check((num * r < 2 * m) == (r >= 21), "exponential vs 2/r crossover")
    check(8 < 3 ** 2 and 2 ** 2 == 4, "real exponent certificate")


def multitaillab():
    expected = ((2, 2, 3), (5, 3, 4), (18, 3, 5), (56, 2, 3),
                (176, 5, 7), (502, 3, 4), (1453, 2, 3), (4218, 3, 5))
    for q in range(3, 11):
        best, count = Fraction(1), 0
        full = (1 << q) - 1

        def plus(a, b):
            out = 0
            for pos in range(q):
                if (b >> pos) & 1:
                    out |= (a << pos) | (a >> ((q - pos) % q))
            return out & full

        for digits in itertools.product(range(3), repeat=q - 1):
            p = 1 + sum(1 << i for i, v in enumerate(digits, 1) if v == 2)
            sj = tuple(i for i, v in enumerate(digits, 1) if v == 1)
            t = p | sum(1 << i for i in sj)
            pt = plus(p, t)
            if pt == full or plus(pt, t) != full:
                continue
            ss = sum(1 << i for i in {(a + b) % q for a, b in itertools.combinations(sj, 2)})
            reached = plus(pt, p) | plus(p, ss)
            count += 1
            best = min(best, Fraction(bin(reached).count("1"), q))
        n, a, b = expected[q - 3]
        check((count, best) == (n, Fraction(a, b)), "multitail scan")


def run():
    small()
    centers()
    lee()
    products()
    amplification()
    multitaillab()


# Source controls change the executable prefix, not this replacement table.
MARK = "# Source controls"
CHANGES = (
    ("gs = (1, 4)", "gs = (1, 2)"),
    ("seen = {0}", "seen = {1}"),
    ("range(budget)", "range(budget + 1)"),
    ("itertools.combinations(generators, j)", "itertools.combinations_with_replacement(generators, j)"),
    ("range(r, 0, -1)", "range(1, r + 1)"),
    ("if x % q != 0", "if x >= 0"),
    ("2 * v - a", "2 * v + a"),
    ("w = 2 * v % q", "w = 3 * v % q"),
    ("v in holes:", "v in b:"),
    ("2 * s * s + 2 * s + 1", "2 * s * s + 2 * s - 1"),
    ("w = 2 * s + 1", "w = 2 * s - 1"),
    ("s - abs(x) + 1", "s - abs(x)"),
    ("2 * h + 1", "2 * h + 2"),
    ("(3, 0), (4, 0)", "(3, 0), (3, 0)"),
    ("(x + t) % p", "(x + t * t) % p"),
    ("q = m * p", "q = m * p + 1"),
    ("2 * k, k", "2 * k + 1, k"),
    ("3 ** ell < 2 * r", "3 ** ell < r"),
    ("r - 1 - ell", "r - ell"),
    ("k + 2 * ell + 1", "k + 5 * ell + 1"),
)


def mutations():
    raw = pathlib.Path(__file__).read_bytes()
    src = raw.decode("ascii")
    check(raw.endswith(b"\n") and b"\r" not in raw, "source endings")
    check(max(map(len, src.splitlines())) <= 115, "source width")
    check(("fl" + "oat") not in src, "source numeric spelling")
    tree = ast.parse(src)
    check(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "source operations")
    prefix, sep, rest = src.partition("\n" + MARK)
    check(bool(sep), "source partition")
    seen = set()
    with tempfile.TemporaryDirectory() as tmp:
        for num, (old, new) in enumerate(CHANGES, 1):
            check(old in prefix, "mutation site")
            data = (prefix.replace(old, new, 1) + sep + rest).encode("ascii")
            sig = hashlib.sha256(data).digest()
            check(sig not in seen, "mutation duplicate")
            seen.add(sig)
            path = pathlib.Path(tmp, "physical_%02d.py" % num)
            path.write_bytes(data)
            results = []
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(path)]
                res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                check(res.returncode == 1 and res.stderr.startswith(b"REJECT "), "surviving mutation %d" % num)
                results.append((res.stdout, res.stderr))
            check(results[0] == results[1] and results[0][0] == b"", "mode-dependent rejection")
    print("physical mutants: %d/%d rejected in both modes" % (len(seen), len(CHANGES)))


def main():
    check(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    run()
    print("PASS exact arithmetic, lifts, sharp centers, Lee, CRT, radix, ternary cover, comparisons")
    if sys.argv[1:]:
        mutations()


if __name__ == "__main__":
    try:
        main()
    except AuditError as exc:
        print("REJECT " + str(exc), file=sys.stderr)
        sys.exit(1)
