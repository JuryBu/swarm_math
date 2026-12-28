"""Finite checks of Clifford corners, trace pairings, signs, stabilizers and residues."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from fractions import Fraction

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
PRIMES = (2, 3, 5, 7, 11, 13)


def check(test, what):
    if not test:
        print("FAIL:", what)
        raise SystemExit(3)


def wt(x):
    return bin(x).count("1")


def sign(x):
    return 1 if x % 2 == 0 else -1


def bits(n, x):
    return [i for i in range(n) if x & (1 << i)]


def masks(n):
    return list(range(1 << n))  # @range


def even(x):
    return wt(x) % 2 == 0  # @even


def inv(n, x, y):
    return sum(wt(y & ((1 << i) - 1)) for i in bits(n, x))  # @inv


def times(n, x, y, aa):
    c = sign(inv(n, x, y))  # @sign
    for i in bits(n, x & y):  # @square
        c *= aa[i]
    return c, x ^ y  # @xor


def slow(n, x, y, aa):
    word = bits(n, x) + bits(n, y)
    coef = 1
    for j in range(len(word)):
        for k in range(len(word) - 1 - j):
            if word[k] > word[k + 1]:
                word[k], word[k + 1] = word[k + 1], word[k]
                coef = -coef
    out = 0
    while word:
        i = word.pop()
        if word and word[-1] == i:
            word.pop()
            coef *= aa[i]
        else:
            out += 2 ** i
    return coef, out


def cross(n, x, s, y, t, aa):
    c, z = times(n, x, y, aa)
    return c * sign(s * wt(y)), z, s ^ t  # @skew


def group(n):
    return [x for x in masks(n) if n % 2 or even(x)]  # @group


def char(x, y):
    return sign(wt(x & y))  # @char


def spec(n):
    return 1 << ((n - 1) // 2)  # @index


def lhs_rank(n, c):
    if n % 2:
        return 1 << c  # @oddst
    if c == 0:
        return 2  # @evopen
    return 1 << (c - 1)  # @evst


def rhs_rank(n, c):
    return 2 if (n - c) % 2 == 0 else 1  # @clspec


def top_trace(i, j, n):
    if i & j or wt(i | j) != n:
        return 0
    ordered = bits(n, i) + bits(n, j)
    switches = sum(a > b for k, a in enumerate(ordered) for b in ordered[k + 1:])
    return sign(switches)


def center(n, aa):
    gen = [(1 << i, 0) for i in range(n)] + [(0, 1)]  # @testgen
    return [(x, s) for x in masks(n) for s in (0, 1)
            if all(cross(n, x, s, y, t, aa) == cross(n, y, t, x, s, aa) for y, t in gen)]


def volume(n, aa):
    c = sign(n * (n - 1) // 2)  # @volsign
    for a in aa:
        c *= a  # @volprod
    return c


def residue(u, v, j):
    pu = (u >> j) & 1  # @pu
    pv = (v >> j) & 1  # @pv
    return (u if pv else 0) ^ (v if pu else 0)  # @tame


def symbol(n, j):
    prefix = 0
    for i in range(2 * j):
        prefix ^= 1 | (2 << i)  # @prefix
    first = prefix ^ (1 | (2 << (2 * j)))  # @sym1
    second = prefix ^ (1 | (4 << (2 * j)))  # @sym2
    return first, second


def corner(n, x, col):
    return (col + wt(x)) % 2  # @corner


def projector(s, sector):
    return Fraction(sign(s * sector), 2)  # @projection


def orb_counts(n, c):
    active = (1 << (n - c)) - 1
    g = group(n)
    pts = {i & active for i in masks(n)}
    count = 0
    while pts:
        b = min(pts)
        orb = {b ^ (i & active) for i in g}  # @orb
        stab = [i for i in g if not (i & active)]  # @stab
        check(orb <= pts, "orbit partitions")
        pts -= orb
        count += len(stab)
    return count


def run():
    rows = []
    for n in range(1, 7):
        aa = PRIMES[:n]
        sets = masks(n)
        hi = (1 << n) - 1
        ev = [i for i in sets if even(i)]
        gs = group(n)
        check(len(sets) == 2 ** n and len(ev) == 2 ** (n - 1), "PBW ranks")
        check(len(gs) == (2 ** n if n % 2 else 2 ** (n - 1)), "sign group")
        check(all(hi in gs and (g ^ hi) in gs for g in gs), "diagonal containment")
        check(all(char(j, 0) == 1 for j in sets), "identity character value")
        chars = {tuple(char(j, g) for g in gs) for j in sets}
        check(len(chars) == len(gs), "character basis")
        for a in chars:
            for b in chars:
                check(sum(x * y for x, y in zip(a, b)) == (len(gs) if a == b else 0), "orthogonality")
        for x in sets:
            for y in sets:
                check(times(n, x, y, aa) == slow(n, x, y, aa), "word reduction")
                k, z = times(n, x, y, aa)
                check((k if z == hi else 0) == top_trace(x, y, n), "unimodular top trace")
                for j in (0, 1):
                    # Multiply p_row e_x p_col in the crossed product independently.
                    if y != 0:
                        check(corner(n, x, corner(n, y, j)) == corner(n, z, j), "bimodule blocks")
                        continue
                    ks = [Fraction(0), Fraction(0)]
                    row = corner(n, x, j)
                    for s in (0, 1):
                        for t in (0, 1):
                            m, b, h = cross(n, 0, s, x, t, aa)
                            ks[h] += m * projector(s, row) * projector(t, j)
                    check(ks == [Fraction(1, 2), Fraction(sign(j), 2)], "corner Fourier coefficients")
                    check(corner(n, x, corner(n, y, j)) == corner(n, z, j), "bimodule blocks")
                # Left-right associativity on each single-generator test vector.
                for i in range(n):
                    c1, w1 = times(n, y, 1 << i, aa)
                    c2, w2 = times(n, x, w1, aa)
                    c3, w3 = times(n, z, 1 << i, aa)
                    check((c1 * c2, w2) == (k * c3, w3), "left-right actions")
        ce = [x for x in ev if all(times(n, x, y, aa) == times(n, y, x, aa) for y in ev)]
        check(ce == ([0] if n % 2 else [0, hi]), "even center")
        cx = center(n, aa)
        check(cx == ([(0, 0)] if n % 2 else [(0, 0), (hi, 1)]), "crossed center")
        check(len(ev) == spec(n) ** 2 * len(ce), "central division degree")
        check(times(n, hi, hi, aa) == (volume(n, aa), 0), "volume square")
        span = {0}
        syms = []
        for j in range((n - 1) // 2):
            u, v = symbol(n, j)
            check((u | v) <= hi and even(u) and even(v), "symbol generators")
            check(times(n, u, v, aa)[0] == -times(n, v, u, aa)[0], "quaternion signs")
            for old in syms:
                for i in (u, v):
                    check(times(n, i, old, aa) == times(n, old, i, aa), "commuting quaternion factors")
            syms.extend((u, v))
            for i in (u, v):
                span |= {b ^ i for b in span}
        span |= {b ^ i for b in span for i in ce}
        check(sorted(span) == ev, "symbol spanning basis")
        if n >= 3:
            u, v = symbol(n, 0)
            check((u, v) == (3, 5), "first quaternion")
            check(residue(u, v, 1) == 5 and residue(u, v, 2) == 3, "coordinate residues")
        fiber = []
        for c in range(n + 1):
            left = orb_counts(n, c)
            rank = n - c
            null = hi ^ ((1 << rank) - 1)
            special = aa[:rank] + (0,) * c
            for x in sets:
                for y in sets:
                    k, z = times(n, x, y, special)
                    if x & y & null:
                        check(k == 0, "nil radical repeated index")
                    elif (x | y) & null:
                        check((z & null) == ((x | y) & null) and k != 0, "nil radical filtration")
            # Maximal semisimple quotient: surviving Clifford generators and parity.
            if rank:
                simples = len(center(rank, aa[:rank]))
            else:
                simples = 2
            check(left == lhs_rank(n, c), "skyscraper orbits")
            check(simples == rhs_rank(n, c), "skyscraper blocks")
            fiber.append((left, simples))
        check((len(gs) == 2) == (n <= 2), "global K-zero obstruction")
        rows.append((n, len(gs), spec(n), fiber))
    return rows


# Each edit is applied only to a tagged executable line, never to a test or expected result.
EDITS = (
    ("range", "1 << n", "1 << (n - 1)"),
    ("even", "== 0", "!= 0"),
    ("inv", "(1 << i) - 1", "(1 << i)"),
    ("sign", "sign(inv(n, x, y))", "1"),
    ("square", "x & y", "x | y"),
    ("xor", "x ^ y", "x | y"),
    ("skew", "sign(s * wt(y))", "sign(t * wt(x))"),
    ("group", "n % 2 or", "n % 2 == 0 or"),
    ("char", "x & y", "x | y"),
    ("index", "(n - 1)", "(n + 1)"),
    ("oddst", "1 << c", "2 << c"),
    ("evopen", "return 2", "return 1"),
    ("evst", "(c - 1)", "c"),
    ("clspec", "== 0", "!= 0"),
    ("testgen", "[(0, 1)]", "[]"),
    ("volsign", "(n - 1)", "(n + 1)"),
    ("volprod", "c *= a", "c += a"),
    ("pu", "u >> j", "v >> j"),
    ("pv", "v >> j", "u >> j"),
    ("tame", "(v if pu else 0)", "(u if pu else 0)"),
    ("prefix", "prefix ^=", "prefix |="),
    ("sym1", "(2 << (2 * j))", "(4 << (2 * j))"),
    ("sym2", "(4 << (2 * j))", "(2 << (2 * j))"),
    ("corner", "col + wt(x)", "col"),
    ("projection", "sign(s * sector)", "sign(sector)"),
    ("orb", "for i in g}", "for i in (0,)}"),
    ("stab", "not (i & active)", "(i & active)"),
)


def mutate():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as tmp:
        for tag, old, new in EDITS:
            where = [i for i, s in enumerate(lines) if s.rstrip().endswith("# @" + tag)]
            check(len(where) == 1 and lines[where[0]].count(old) == 1, "edit locus " + tag)
            cp = list(lines)
            i = where[0]
            cp[i] = cp[i].replace(old, new)
            dst = Path(tmp, tag + ".py")
            dst.write_bytes("".join(cp).encode("ascii"))
            args = [sys.executable] + flags + [os.fspath(dst), "--child"]
            p = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            check(p.returncode == 3 and p.stdout.startswith(b"FAIL:") and not p.stderr, "mutant " + tag)


if __name__ == "__main__":
    result = run()
    if sys.argv[1:] != ["--child"]:
        mutate()
        for rank, k0, ix, pairs in result:
            print("n=%d K0=(%d,2) index=%d strata(L,R)=%s" % (rank, k0, ix, pairs))
        print("Physical single-line mathematical mutants killed: %d/%d" % (len(EDITS), len(EDITS)))
