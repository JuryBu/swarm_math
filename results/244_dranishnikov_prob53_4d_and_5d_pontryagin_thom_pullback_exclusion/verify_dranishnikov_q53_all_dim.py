"""Finite F_2 certificate for the cohomological calculation, not a manifold recognizer."""
import argparse
import ast
import itertools
import operator
import pathlib
import subprocess
import sys
import tempfile


def check(ok, code):
    if not ok:
        raise ValueError("CHECK:" + code)


def ids(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def paritysum(terms):
    value = 0
    for term in terms:
        value ^= term
    return value


# W has basis (Klein index i, torus subset j), index 4*i+j:
# K = (1,a,b,k) in a crosscap basis, a^2=b^2=k and ab=0.
# T = (1,t,s,ts), exterior. The common top class has index 15.
# A and B from S^2 x S^2 have indices 16 and 17.
A, B, TOP = 1 << 16, 1 << 17, 1 << 15
ORIENTATION = (1 << 4) ^ (1 << 8)


def kprod(i, j):
    if i == 0 or j == 0:
        return max(i, j)
    if i == j and i in (1, 2):
        return 3
    return None


def basis_prod(i, j):
    if i == 0 or j == 0:
        return 1 << max(i, j)
    if max(i, j) >= 16:
        return TOP if {i, j} == {16, 17} else 0
    k = kprod(i >> 2, j >> 2)
    v, w = i & 3, j & 3
    if k is None or (v & w):
        return 0
    return 1 << (4 * k + (v | w))


def cup(x, y):
    return paritysum(basis_prod(i, j) for i in ids(x) for j in ids(y))


def degree(i):
    if i >= 16:
        return 2
    return (0, 1, 1, 2)[i >> 2] + (0, 1, 1, 2)[i & 3]


def sq1(x):
    return paritysum(1 << (12 + (i & 3)) for i in ids(x) if (i >> 2) in (1, 2))


def thom_top(x, line, euler, product=cup, square_one=sq1):
    # The three Cartan terms are represented by their coefficients before U.
    return product(x, x) ^ product(square_one(x), line) ^ product(x, euler)


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            lead = row.bit_length()
            if lead not in pivots:
                pivots[lead] = row
                break
            row ^= pivots[lead]
    return len(pivots)


def span(basis):
    return [paritysum(basis[i] for i in ids(m)) for m in range(1 << len(basis))]


def verify():
    bs = [1 << i for i in range(18)]
    groups = [[bs[i] for i in range(18) if degree(i) == d] for d in range(5)]
    check(list(map(len, groups)) == [1, 4, 8, 4, 1], "betti")
    k, a, b, t, s = bs[12], bs[4], bs[8], bs[1], bs[2]
    check(cup(a, a) == cup(b, b) == k and cup(a, b) == 0, "crosscap")
    check(cup(t, t) == cup(s, s) == 0 and cup(t, s) == bs[3], "torus")
    check(cup(A, B) == TOP and cup(A, A) == cup(A, a) == 0, "sum")
    check(ORIENTATION == (a ^ b) and cup(ORIENTATION, ORIENTATION) == 0, "orientation")
    check(sq1(a) == sq1(b) == k and sq1(t) == sq1(s) == sq1(A) == 0, "sq1_generators")
    for x, y in itertools.product(bs, repeat=2):
        check(cup(x, y) == cup(y, x), "commute")
        check(sq1(cup(x, y)) == (cup(sq1(x), y) ^ cup(x, sq1(y))), "derivation")
        for z in bs:
            check(cup(cup(x, y), z) == cup(x, cup(y, z)), "associate")
    check(rank([3, 2]) == 2, "rank_control")
    for d, left in enumerate(groups):
        right = groups[4 - d]
        rows = [sum(1 << j for j, y in enumerate(right) if cup(x, y) == TOP) for x in left]
        check(rank(rows) == len(left), "duality")
    for z in span(groups[3]):
        check(sq1(z) == cup(ORIENTATION, z), "wu1")
    checks = [0, 0, 0, 0]
    for x in span(groups[2]):
        xx = cup(x, x)
        check(xx == 0, "wu2")
        check(cup(sq1(x), ORIENTATION) == sq1(sq1(x)) == 0, "mixed")
        euler = A
        restriction = cup(x, euler)
        check(restriction == (TOP if x & B else 0), "restriction")
        out = thom_top(x, ORIENTATION, euler)
        check(out == restriction, "thom")
        checks[(2 if restriction else 0) + (1 if out else 0)] += 1
    check(checks == [128, 0, 0, 128], "histogram")
    # Off-hypothesis fixture: omitting the mixed term is invisible in the main example.
    check(thom_top(cup(a, s), t, 0) == TOP, "mixed_control")
    # In CP^2, h^2 is the top class. Model its 1-dimensional middle-degree pairing.
    # This independent control probes a nonzero bottom Sq^2 term (unlike N).
    for x, e in itertools.product(range(2), repeat=2):
        out = thom_top(x, 0, e, product=operator.and_, square_one=lambda val: 0)
        check(out == (x & (1 ^ e)), "cp2")
    # An odd-on-a-sphere Euler class is nonzero irrespective of orientation character.
    # Enumerate possible Wu and Euler masks; accepted pairs obey Gysin-kernel membership.
    accepted = 0
    for wu, e in itertools.product(range(8), range(1, 8)):
        disk = wu ^ e
        if disk in (0, e):
            check((disk == 0) == (wu != 0), "gysin")
            check((wu == e) == (wu != 0), "whitney")
            accepted += 1
    check(accepted == 14, "accepted")
    return "PASS betti=1,4,8,4,1 PD2=8 rank4_lifts=128 Sq2_nonzero=128 complement=128 gysin_pairs=14"


# Physical variants (code is changed on disk, then run in fresh interpreters).
MUTATIONS = (
    ("return 3", "return 2", "crosscap"),
    ("if k is None or (v & w):", "if k is None:", "torus"),
    ("{i, j} == {16, 17}", "{i, j} == {16}", "sum"),
    ("(1 << 4) ^ (1 << 8)", "(1 << 4)", "orientation"),
    ("if (i >> 2) in (1, 2)", "if (i >> 2) == 1", "sq1_generators"),
    ("row ^= pivots[lead]", "row = 0", "rank_control"),
    ("euler = A", "euler = B", "restriction"),
    (" ^ product(x, euler)", " ^ 0", "thom"),
    (" ^ product(square_one(x), line)", " ^ 0", "mixed_control"),
    ("[128, 0, 0, 128]", "[127, 0, 0, 129]", "histogram"),
    ("return product(x, x) ^", "return 0 ^", "cp2"),
    ("disk = wu ^ e", "disk = wu", "gysin"),
)


def mutation_run():
    source = pathlib.Path(__file__).read_bytes()
    prefix, sep, suffix = source.partition(b"# Physical variants (")
    check(bool(sep), "source_split")
    with tempfile.TemporaryDirectory() as temp:
        dest = pathlib.Path(temp).joinpath("changed.py")
        for old, new, sentinel in MUTATIONS:
            old, new = old.encode("ascii"), new.encode("ascii")
            check(prefix.count(old) == 1 and old != new, "unique_site")
            dest.write_bytes(prefix.replace(old, new) + sep + suffix)
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(dest)]
                r = subprocess.run(cmd, capture_output=True, timeout=30)
                check(r.returncode != 0 and r.stderr.strip().endswith(("CHECK:" + sentinel).encode()),
                      "mutant_survived_or_wrong_kill:" + sentinel)
    return "PHYSICAL_KILLS=%d/%d per_mode=B-S,B-S-O" % (len(MUTATIONS), len(MUTATIONS))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    raw = pathlib.Path(__file__).read_bytes()
    check(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "format")
    check(all(len(line) <= 115 for line in raw.splitlines()), "width")
    tree = ast.parse(raw)
    bad = "fl" + "oat"
    check(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "ast")
    check(not any(isinstance(n, ast.Constant) and type(n.value).__name__ == bad for n in ast.walk(tree)), "const")
    print(verify())
    if args.mutate:
        print(mutation_run())


if __name__ == "__main__":
    main()
