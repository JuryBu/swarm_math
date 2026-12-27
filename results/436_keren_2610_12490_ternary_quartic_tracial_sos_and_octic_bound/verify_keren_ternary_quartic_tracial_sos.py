"""Exact finite identities; no matrix-size sampling proves a universal implication."""
import argparse
import ast
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import subprocess
import sys
import tempfile


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def words(abc, d):
    return ["".join(p) for p in product(abc, repeat=d)]


def rot(w):
    return min(w[i:] + w[:i] for i in range(len(w)))


def br(w):
    return min(rot(w), rot(w[::-1]))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def div(a, b):
    return Q(a) * Q(b) ** -1


def minors(h):
    a = [list(map(Q, row)) for row in h]
    n = len(a)
    need(all(a[i][j] == a[j][i] for i in range(n) for j in range(n)), "symmetry")
    out = []
    acc = 1
    for i in range(n):
        p = a[i][i]
        need(p > 0, "positive pivot " + str(i))
        acc *= p
        out.append(acc)
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                a[j][k] -= div(a[j][i] * a[i][k], p)
    return out


MIDDLE = (19, -7, -12, -12, 2, 10, 12, -7)
GAPS = (2, 0, 1, 0, 1, 0, 2)
CENTERS = "00001111 00010111 00011011 00100111 00101011 00101101 00110011 01010101".split()
MULT = (8, 16, 8, 8, 16, 8, 4, 2)
T = 100
EVEN = (100000000, 1899960000, 14099600000, 51181240000,
        148341200000, 584154160000, 1762145120000, 176109034144728994848)
ODD = (200, 20000, 1000000, 100000000, 18846000000, 1757128970000,
       54088150145900, 3138737236243521)
SKEW_WORD = "0012"


def m8(w):
    k = w.count("1")
    if k % 2:
        return 0
    if k == 4:
        return MIDDLE[CENTERS.index(br(w))]
    if k in (0, 8):
        return T ** 4
    if k == 6:
        w = w.translate(str.maketrans("01", "10"))
    return T * GAPS[w.rindex("1") - w.index("1") - 1]


def octic():
    orbit = Counter(br(w) for w in words("01", 8) if w.count("1") == 4)
    need(sorted(orbit) == CENTERS, "middle representatives")
    need(tuple(orbit[v] for v in CENTERS) == MULT, "orbit multiplicities")
    need(dot(MULT, MIDDLE) == -6 and sum(MULT) == 70, "signed separating value")
    need(all(m8(w) == m8(br(w)) for w in words("01", 8)), "tracial involution")
    a = sorted(words("01", 4), key=lambda w: (w.count("1") % 2, w.count("1"), w))
    h = [[m8(x[::-1] + y) for y in a] for x in a]
    need(not any(v for row in h[:8] for v in row[8:]), "parity blocks")
    need(tuple(minors([r[:8] for r in h[:8]])) == EVEN, "even minors")
    need(tuple(minors([r[8:] for r in h[8:]])) == ODD, "odd minors")
    full_m = minors(h)
    need(tuple(full_m[:8]) == EVEN, "full even prefix")
    need(tuple(full_m[8:]) == tuple(EVEN[-1] * v for v in ODD), "full odd suffix")


BASIS = (("001", "010"), ("010", "100"), ("011", "101"), ("101", "110"), ("010", "101"))
G = ((68, -15, -51, 30, 117), (-15, 68, 30, -51, -117), (-51, 30, 68, -15, -117),
     (30, -51, -15, 68, 117), (117, -117, -117, 117, 340))


def sextic():
    w = words("01", 6)
    need(len(set(map(rot, w))) == 14 and len(set(map(br, w))) == 13, "necklace count")
    need(len(set(x.count("1") for x in w)) == 7, "abelian rank")
    h = [[Q(z, 340) for z in row] for row in G]
    ref = [Q(1, 5), Q(4399, 115600), Q(1573, 578000), Q(3034, 52200625), Q(9287, 8874106250)]
    need(minors(h) == ref, "positive Weyl minors")
    lhs = Counter()
    rhs = Counter()
    for i, p in enumerate(BASIS):
        for j, q in enumerate(BASIS):
            for a, x in enumerate(p):
                for b, y in enumerate(q):
                    lhs[rot(x[::-1] + y)] += (-1) ** (a + b) * h[i][j]
    for s in w:
        rhs[rot(s)] += {2: Q(1, 15), 3: Q(-1, 10), 4: Q(1, 15)}.get(s.count("1"), 0)
    need(all(lhs[k] == rhs[k] for k in set(lhs) | set(rhs)), "Weyl cyclic Gram")


def blk(i, j, sign):
    return ((i + j, Q(1, 2)), (j + i, Q(sign, 2)))


def pair(u, v, canon):
    return sum(a * b for x, a in u for y, b in v if br(x[::-1] + y) == canon)


def quartic():
    abc = "012"
    w = words(abc, 4)
    basis = sorted(set(map(br, w)))
    need(len(basis) == 21 and len(set(map(rot, w))) == 24, "ternary bracelet dimension")
    need(len(set(tuple(sorted(x)) for x in w)) == 15, "ternary abelian rank")
    need(rot(SKEW_WORD) == "0012" and rot(SKEW_WORD[::-1]) == "0021", "skew counterexample")
    need(rot(SKEW_WORD) != rot(SKEW_WORD[::-1]) and br(SKEW_WORD) == br(SKEW_WORD[::-1]), "skew class")
    for b in basis:
        for i, j, k, l in product(abc, repeat=4):
            mixed = pair(blk(i, j, 1), blk(k, l, -1), b)
            c = pair(blk(i, j, -1), blk(k, l, -1), b)
            m = pair(blk(i, k, 1), blk(j, l, 1), b) - pair(blk(i, l, 1), blk(j, k, 1), b)
            need(mixed == 0 and c == m, "compound identity")
    types = [(r, t) for r in range(1, 7) for t in range(4)
             if r * (r + 1) + t * (t + 1) <= 14]
    need([p for p in types if min(p) >= 2] == [(2, 2)], "face ranks")
    def red(s):
        return s.replace("2", "")
    for x, y in product(words(abc, 2), repeat=2):
        need(red(x[::-1] + y) == red(x)[::-1] + red(y), "central star-product")
    need(len(set(red(s) for s in w)) == 31, "central homogeneous basis")


def clifford():
    x = ((0, 1), (1, 0))
    z = ((1, 0), (0, -1))
    u = ((1, 0), (0, 1))
    def kron(a, b):
        return [[a[i // 2][j // 2] * b[i % 2][j % 2] for j in range(4)] for i in range(4)]
    e = (kron(x, u), kron(z, x), kron(z, z))
    for i, j in product(range(3), repeat=2):
        for p, q in product(range(4), repeat=2):
            v = dot(e[i][p], e[j][q]) + dot(e[j][p], e[i][q])
            need(v == 2 * int(i == j and p == q), "Clifford relation")


def baseline():
    octic()
    sextic()
    quartic()
    clifford()
    print("S84: 16/16 positive pivots; L=-6; abelian coefficient=70")
    print("Binary sextics: 14 necklaces, 13 bracelets, 7 Weyl directions, 5x5 Gram checked.")
    print("Ternary quartics: 21 bracelets, 24 necklaces, skew 0012!=0021, compound & Clifford exact.")


# Each mutation edits executable mathematics, not a display string or expected output.
def edits():
    return [
        ("(19, -7,", "(18, -7,"), ("-12, -12, 2", "-11, -12, 2"),
        ("2, 10, 12, -7)", "2, 10, 12, -8)"), ("GAPS = (2", "GAPS = (3"),
        ("T = 100", "T = 99"), ("T ** 4", "T ** 3"), ("if k % 2:", "if k % 3:"),
        ("if k == 6:", "if k == 5:"), ('w.index("1") - 1]', 'w.index("1") - 2]'),
        ("MIDDLE[CENTERS.index(br(w))]", "MIDDLE[CENTERS.index(br(w)) - 1]"),
        ("68, -15, -51, 30", "67, -15, -51, 30"), ("117, 340", "117, 341"),
        ('("001", "010")', '("001", "011")'), ('("101", "110")', '("101", "010")'),
        ("Q(z, 340)", "Q(z, 339)"), ("(-1) ** (a + b)", "(-1) ** (a * b)"),
        ("lhs[rot(x[::-1] + y)]", "lhs[rot(x + y)]"), ("Q(-1, 10)", "Q(-1, 11)"),
        ("Q(sign, 2)", "Q(sign, 3)"), ("min(rot(w), rot(w[::-1]))", "min(rot(w), rot(w))"),
        ("<= 14]", "<= 20]"), ('s.replace("2", "")', 's.replace("1", "2")'),
        ("kron(z, z))", "kron(x, z))"), ("kron(z, x)", "kron(x, x)"),
        ("a[i // 2][j // 2]", "a[i % 2][j // 2]"), ("a[i][i]", "a[i][0]"),
        ("a[i][k], p)", "a[i][k], p + 1)"), ("rot(x[::-1] + y)", "rot(y[::-1] + y)"),
        ('SKEW_WORD = "0012"', 'SKEW_WORD = "0011"'),
        ('SKEW_WORD = "0012"', 'SKEW_WORD = "0102"'),
    ]


def mutate(source):
    header = source.split("# Each mutation", 1)[0]
    tail = source[len(header):]
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, "physical_mutant.py")
        opts = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
        def run():
            return subprocess.run([sys.executable] + opts + [str(path)],
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=15)
        path.write_bytes(source.encode("ascii"))
        original = run()
        need(original.returncode == 0 and not original.stderr, "baseline execution")
        seen = set()
        for i, (old, new) in enumerate(edits(), 1):
            need(header.count(old) == 1, "unique source edit " + str(i))
            variant = header.replace(old, new) + tail
            need(variant not in seen, "duplicate mutation")
            seen.add(variant)
            path.write_bytes(variant.encode("ascii"))
            out = run()
            need(out.returncode != 0 and b"ValueError" in out.stderr, "survivor/non-semantic crash " + str(i))
        print("physical_source_mutants=" + str(len(seen)) + "; survivors=0")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    raw = Path(__file__).read_bytes()
    src = raw.decode("ascii")
    need(b"\r" not in raw and max(map(len, raw.splitlines())) <= 115, "source format")
    forbidden = (ast.Div, ast.Assert)
    need(not any(isinstance(n, forbidden) for n in ast.walk(ast.parse(src))), "source AST")
    need(not any(isinstance(n, ast.Constant) and isinstance(n.value, float)
                 for n in ast.walk(ast.parse(src))), "floating literal")
    baseline()
    if args.mutate:
        mutate(src)


if __name__ == "__main__":
    main()
