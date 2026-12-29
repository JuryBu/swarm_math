"""Finite algebraic witnesses for a blind review. No external data or packages."""
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path


class Disproved(Exception):
    pass


def need(condition, message):
    if not condition:
        raise Disproved(message)


def dot(a, b):
    return bin(a & b).count("1") % 2


def linear(columns, vector):
    result = 0
    for i, v in enumerate(columns):
        if vector & (1 << i):
            result ^= v
    return result


def rank(columns):
    pivots = {}
    for value in columns:
        while value:
            i = value.bit_length() - 1
            if i not in pivots:
                pivots[i] = value
                break
            value ^= pivots[i]
    return len(pivots)


def product(a, b):
    c = (a & 1) * b
    c ^= (b & 1) * (a & ~1)
    return c


def monomial(i, j):
    if i == 0 or j == 0:
        return 1 << (i + j)
    return 0


def dual_action(dimension, a, character):
    values = [dot(character, product(a, 1 << j)) for j in range(dimension)]
    return sum(v << j for j, v in enumerate(values))


def radicals(e):
    n = e + 1
    ring = range(1 << n)
    for a, b in itertools.product(ring, repeat=2):
        table = [linear([monomial(i, j) for j in range(n)], b) for i in range(n)]
        need(product(a, b) == linear(table, a), "radical-square-zero multiplication")
        for f in ring:
            need(dot(dual_action(n, a, f), b) == dot(f, product(a, b)), "dual action pairing")
    cols = [dual_action(n, 1 << j, 1 << (i + 1)) for i in range(e) for j in range(n)]
    need(rank(cols) == n, "dual cover surjectivity")
    kernel = {w for w in range(1 << len(cols)) if linear(cols, w) == 0}
    need(len(kernel) == 1 << (e * e - 1), "dual cover nullity")
    scalar_mask = sum(1 << (n * i) for i in range(e))
    need(all(not (v & scalar_mask) for v in kernel), "kernel killed by radical")
    if e == 2:
        witness = [4, 2 << n, 2 ^ (4 << n)]
        need({linear(witness, w) for w in range(8)} == kernel, "three explicit syzygies")
    # Every subsequent free cover of k^t is a coordinatewise augmentation.
    t = rank(kernel)
    betti = [e, t]
    for depth in range(1, 5):
        columns = [(1 << i) if j == 0 else 0 for i in range(t) for j in range(n)]
        image_rank = rank(columns)
        need(image_rank == t, "residue cover rank")
        next_t = len(columns) - image_rank
        radicals_only = [1 << (i * n + j) for i in range(t) for j in range(1, n)]
        need(rank(radicals_only) == next_t, "next minimal syzygy basis")
        need(all(linear(columns, w) == 0 for w in radicals_only), "successive boundaries")
        betti.append(next_t)
        t = next_t
    wanted = [e] + [(e * e - 1) * e ** i for i in range(5)]
    need(betti == wanted, "Betti recurrence including dual-number control")
    return betti


def symmetry():
    group = list(itertools.permutations(range(3)))
    mul = [[group.index(tuple(a[b[j]] for j in range(3))) for b in group] for a in group]
    size = len(group)
    inv = [row.index(0) for row in mul]
    reflections = [group.index((1, 0, 2)), group.index((0, 2, 1))]
    cycle = group.index((1, 2, 0))

    def translate(g, v):
        return linear([1 << j for j in mul[g]], v)

    def right(v, g):
        return linear([1 << row[g] for row in mul], v)

    def differences(v):
        return [translate(g, v) ^ v for g in reflections]

    def trace_pair(g):
        return 1 << inv[g]

    for a, b in itertools.product(range(size), repeat=2):
        lhs = trace_pair(mul[a][b])
        rhs = sum(((trace_pair(b) >> mul[c][a]) & 1) << c for c in range(size))
        need(lhs == rhs, "left equivariance of Frobenius identification")
        need(((trace_pair(a) >> b) & 1) == int(mul[b][a] == 0), "dual group basis")
    fixed = [v for v in range(1 << size) if not any(differences(v))]
    need(fixed == [0, (1 << size) - 1], "finite regular invariants")
    for v in range(1 << size):
        for g in range(size):
            need([right(z, g) for z in differences(v)] == differences(right(v, g)), "right linearity")
    orders = []
    subgroups = [[0], [0, reflections[0]], [0, cycle, inv[cycle]], list(range(size))]
    for subgroup in subgroups:
        mask = sum(1 << g for g in subgroup)
        for a, b in itertools.product(subgroup, repeat=2):
            for i in range(size):
                z = 1 << i
                lhs = right(translate(a, z), b) & mask
                rhs = right(translate(a, z & mask), b)
                need(lhs == rhs, "subgroup projection is a bimodule map")
        # S3 acts on V=F2^3 by permuting its basis. Impose balanced relations
        # gh tensor e_j = g tensor h e_j, including nonabelian products.
        rels = []
        for g, h, j in itertools.product(range(size), subgroup, range(3)):
            left = 1 << (3 * mul[g][h] + j)
            right_term = 1 << (3 * g + group[h][j])
            rels.append(left ^ right_term)
        action = [1 << group[g][j] for g in range(size) for j in range(3)]
        need(all(linear(action, r) == 0 for r in rels), "multiplication kills balanced relations")
        quotient_dim = 3 * size - rank(rels)
        need(quotient_dim == 3 * (size // len(subgroup)), "induction dimension")
        if len(subgroup) == size:
            need(rank(action) == quotient_dim, "final induction-to-module isomorphism")
        orders.append(quotient_dim)
    return orders


def chain_checks():
    # Split normal forms over F2, varying the dimensions including terminal zero spaces.
    cases = 0
    for a, h, b, k in itertools.product(range(1, 4), range(1, 4), range(3), range(3)):
        # C0=A, C1=A+H+B, C2=B+K, C3=K. H1=H is the ONLY intended homology.
        d1 = [1 << i for i in range(a)] + [0] * (h + b)
        d2 = [1 << (a + h + i) for i in range(b)] + [0] * k
        d3 = [1 << (b + i) for i in range(k)]
        aug = [1 << i for i in range(h)] + [0] * b
        need(rank(d1) == a, "degree-zero surjection")
        need(all(linear(d1, x) == 0 for x in d2), "chain condition at D1")
        need(all(linear(d2, x) == 0 for x in d3), "chain condition at D2")
        need(len(d2) - rank(d2) == rank(d3) == k, "exact upper tail")
        cycles = [v for v in range(1 << len(d1)) if not linear(d1, v)]
        boundaries = {linear(d2, w) for w in range(1 << len(d2))}
        red = lambda v: linear(aug, v >> a)
        need({v for v in cycles if red(v) == 0} == boundaries, "trimmed augmentation kernel")
        need({red(v) for v in cycles} == set(range(1 << h)), "trimmed augmentation onto")
        cases += 1
    for width in range(1, 10):
        # Z-translation on polynomials supported on [0,width); output includes width.
        images = [(v << 1) ^ v for v in range(1 << width)]
        need(len(set(images)) == 1 << width, "bounded support on infinite cyclic group")
    return cases


def calculate():
    data = [radicals(e) for e in range(1, 4)]
    induced = symmetry()
    count = chain_checks()
    return "Betti={} ; induced={} ; trim={} ; support_windows=9".format(data, induced, count)


# Each edit replaces one real executable expression on exactly one source line.
EDITS = [
    ("(a & 1) * b", "(a >> 1) * b"),
    ("(a & ~1)", "(a & 1)"),
    ("1 << (i + j)", "1 << abs(i - j + 1)"),
    ("dot(character, product(a, 1 << j))", "dot(character, product(a, j))"),
    ("sum(v << j for j, v", "sum(v << (j + 1) for j, v"),
    ("1 << (i + 1)) for i", "1 << i) for i"),
    ("2 ^ (4 << n)", "4 ^ (2 << n)"),
    ("if j == 0 else 0 for i in range(t)", "if j == 1 else 0 for i in range(t)"),
    ("range(1, n)]", "range(0, n - 1)]"),
    ("in mul[g]], v)", "in [row[g] for row in mul]], v)"),
    ("1 << row[g] for row in mul], v)", "1 << j for j in mul[g]], v)"),
    ("return 1 << inv[g]", "return 1 << g"),
    ("translate(g, v) ^ v", "translate(g, v)"),
    ("[0, cycle, inv[cycle]]", "[0, cycle, cycle]"),
    ("3 * mul[g][h] + j", "3 * mul[h][g] + j"),
    ("3 * g + group[h][j]", "3 * g + j"),
    ("[1 << group[g][j] for g", "[1 << j for g"),
    ("1 << (a + h + i)", "1 << (a + i)"),
    ("1 << (b + i)", "1 << i"),
    ("red = lambda v: linear(aug, v >> a)", "red = lambda v: linear(aug, v)"),
    ("images = [(v << 1) ^ v", "images = [(((v << 1) % (1 << width)) | (v >> (width - 1))) ^ v"),
]


def flags():
    f = sys.flags
    return (f.dont_write_bytecode, f.no_site, f.optimize)


def mutate():
    path = Path(__file__)
    raw = path.read_bytes()
    body, suffix = raw.split(b"# Each edit", 1)
    mode = flags()
    args = (["-B"] * mode[0]) + (["-S"] * mode[1]) + (["-O"] * mode[2])
    signature = ",".join(map(str, mode))
    killed = []
    with tempfile.TemporaryDirectory(prefix="indep_spli_sfli_") as tmp:
        for i, (original, changed) in enumerate(EDITS):
            old, new = original.encode("ascii"), changed.encode("ascii")
            need(body.count(old) == 1, "ambiguous physical edit " + str(i))
            edited = body.replace(old, new) + b"# Each edit" + suffix
            pair = zip(raw.splitlines(), edited.splitlines())
            need(sum(x != y for x, y in pair) == 1, "non-single-line mutation")
            child = os.path.join(tmp, "variant_" + str(i) + ".py")
            with open(child, "wb") as stream:
                stream.write(edited)
            proc = subprocess.run([sys.executable] + args + [child, "--child", signature],
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            need(proc.returncode == 31 and proc.stdout.startswith(b"MATH:") and not proc.stderr,
                 "survival, crash, or unexpected flags for mutation " + str(i) + " " + repr(proc.stderr))
            killed.append(i)
    return "physical_math_mutants_killed={}/{} fresh_children=yes".format(len(killed), len(EDITS))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:2] == ["--child"]:
        if sys.argv[2] != ",".join(map(str, flags())):
            return 90
        try:
            calculate()
        except Disproved as ex:
            print("MATH:" + str(ex))
            return 31
        return 0
    print(calculate())
    if sys.argv[1:] == ["--mutate"]:
        print(mutate())
    elif sys.argv[1:]:
        return 91
    return 0


if __name__ == "__main__":
    sys.exit(main())
