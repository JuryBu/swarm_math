from __future__ import annotations

"""Exact finite checks of identities, not a test of infinite-dimensional chaos."""

import hashlib
import json
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path


class Rejection(Exception):
    pass


def check(test, condition):
    if not condition:
        raise Rejection(test)


def step(x):
    a, b = x
    return -b, a - b


def back(x):
    a, b = x
    return b - a, -a


def wp(x, n):
    if n < 0:
        for _ in range(-n):
            x = back(x)
    else:
        for _ in range(n):
            x = step(x)
    return x


def act(cols):
    size = len(cols)
    return tuple(step(cols[(j - 1) % size]) for j in range(size))


def orbit_column(seeds, index):
    period = len(seeds)
    q, r = divmod(index, period)
    return wp(seeds[r], q * period)


def digits(depth):
    nodes = [0]
    for _ in range(depth):
        nodes = [4 * a + b for a in nodes for b in (0, 1)]
    return tuple(sorted(nodes))


def lock_time(depth):
    return (4 ** depth) // 2


def root(exp, size):
    quotient, index = divmod(exp, size // 2)
    sign = 1 if quotient % 2 == 0 else -1
    return index, sign


def child_on_grid(parent, old_depth, new_depth):
    return parent * 4 ** (new_depth - old_depth) + 1


def glue(a, b):
    return Q(a + b, 2), Q(a - b, 2)


def weighted(values):
    return sum((Q(v * v, (1 + abs(j)) ** 2) for j, v in values.items()), Q(0))


def shift(values, n):
    return {j - n: v for j, v in values.items()}


def project(values, radius):
    return {j: v for j, v in values.items() if -radius <= j <= radius}


def gap_numerator(tick, dil, offset, gap, size):
    # Basis powers of a primitive size-th root; size is a power of two.
    # This is size times the translated Fourier probe (no numerical FFT).
    result = [0] * (size // 2)
    for k in range(size):
        exp = offset * tick + k * (dil * tick - gap)
        pos, sign = root(exp, size)
        result[pos] += sign
    return tuple(result)


def tail_tick(tick, level, size):
    return (4 ** level * tick) % size


def gram_gap(gap, size):
    # The mean of the indicator at one grid point is exactly 1/size.
    values = tuple(int(j == gap) for j in range(size))
    return Q(sum(values), size)


def sample_classes(start, period, limit):
    return tuple(start + k * period for k in range(-limit, limit + 1))


def non_rigid_scale(n):
    # Unique k >= 1 with 4^(k-1) <= n < 4^k; witness t = 4^(-k-1) in D.
    k = 1
    while 4 ** k <= n:
        k += 1
    return k, Q(n, 4 ** (k + 1))


def scalar_h(j):
    return Q(1, 2 ** abs(j))


def scalar_transfer(j, n):
    return scalar_h(j + n) * (scalar_h(j) ** -1)


def scalar_hs_tail(p):
    return Q(2, 4 ** p - 1)


def matmul(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def matadd(a, b):
    return [[x + y for x, y in zip(row, col)] for row, col in zip(a, b)]


def phi_lift(w, a, b, u, uinv):
    c = matadd(a, matmul(b, u))
    return matmul(matmul(w, c), uinv)


def algebra():
    check("W", step((3, 7)) == (-7, -4))
    check("Winv", back((3, 7)) == (4, -3))
    for x in ((3, 7), (-2, 5), (9, -1), (0, 4)):
        check("group", wp(x, 3) == x and wp(x, -4) == back(x) and wp(wp(x, 7), -7) == x)
    e, f = (2, 5), (-3, 7)
    expected = ((2, 5), (-3, 7), (3, -2), (10, 3), (-5, -3), (-7, -10))
    cols = tuple(orbit_column((e, f), j) for j in range(6))
    check("seeded", cols == expected)
    check("negative-column", orbit_column((e, f), -5) == f and orbit_column((e, f), -1) == expected[-1])
    once = ((10, 3), (-5, -3), (-7, -10), (2, 5), (-3, 7), (3, -2))
    check("right-shift", act(cols) == once and once != cols)
    check("period-two", act(once) == cols)
    perturbed = list(cols)
    perturbed[3] = (11, 3)
    check("broken-orbit", act(act(perturbed)) != tuple(perturbed))
    for n in (1, 2, 3, 5, 8):
        vals = [p for r in range(n) for p in sample_classes(r, n, 3)]
        check("residues", sorted(vals) == list(range(-3 * n, 4 * n)))
    check("prefix-tree", digits(2) == (0, 1, 4, 5))
    check("deep-tree", digits(3) == (0, 1, 4, 5, 16, 17, 20, 21))
    for m in range(2, 6):
        size = 4 ** m
        n = lock_time(m)
        check("clock", 2 * n == size)
        for d in range(m):
            for a in digits(d):
                t = a * 4 ** (m - d)
                child = child_on_grid(a, d, m)
                check("child", child == t + 1 and child in digits(m))
                check("parent-phase", root(n * t, size) == (0, 1))
                check("child-phase", root(n * child, size) == (0, -1))
                check("parent-period", root(size * t, size) == (0, 1))
    for size in (4, 16, 64):
        for m in range(-2 * size, 2 * size):
            r = m % size
            oracle = (r, 1) if 2 * r < size else (r - size // 2, -1)
            check("cyclotomic", root(m, size) == oracle)
    for a, b in ((3, -2), (-4, 5), (5, 5), (6, -6)):
        c, d = glue(a, b)
        check("sum-and-flip", c + d == a and c - d == b)
    v = {-4: 5, -1: -3, 0: 2, 2: 9}
    check("weight", weighted(v) == Q(65, 4))
    check("signed-shift", shift(v, 2) == {-6: 5, -3: -3, -2: 2, 0: 9})
    check("truncate", project(v, 2) == {-1: -3, 0: 2, 2: 9})
    for j in range(-9, 10):
        delta = {j: 1}
        for n in (-1, 1):
            check("shift-bound", weighted(shift(delta, n)) <= 4 * weighted(delta))
        check("inverse-shift", shift(shift(delta, 1), -1) == delta)
    for d in (2, 3):
        size = 4 ** d
        for t in digits(d):
            for m in range(d + 2):
                tail = tail_tick(t, m, size)
                oracle = sum(((t >> (2 * s)) & 3) * 4 ** (s + m) for s in range(max(0, d - m)))
                check("digit-discard", tail == oracle and 3 * tail <= size)
        gap = 9 * size // 16
        check("nonzero-mean", gram_gap(gap, size) == Q(1, size))
        for dil in (1, 4, 16):
            for t in range(size):
                for r in (-2, 0, 1):
                    vals = gap_numerator(t, dil, r, gap, size)
                    expect = [0] * (size // 2)
                    if (dil * t) % size == gap:
                        j, sign = root(r * t, size)
                        expect[j] = size * sign
                    check("gap-transform", vals == tuple(expect))
                    if t in digits(d):
                        check("annihilation", not any(vals))
    # Proposition 2: non-rigidity phase window n * 4^(-k-1) in [1/16, 1/4).
    for n in (1, 2, 3, 4, 5, 15, 16, 17, 63, 64, 255, 256, 1000):
        k, phase = non_rigid_scale(n)
        check("non-rigid-k", 4 ** (k - 1) <= n < 4 ** k)
        check("non-rigid-window", Q(1, 16) <= phase < Q(1, 4))
    # Corollary 4: scalar bilateral shift transfer and exact Hilbert-Schmidt tail.
    for p in (3, 5, 7):
        partial = sum(2 * scalar_transfer(0, i * p) ** 2 for i in range(1, 4))
        rem = Q(2, 4 ** (3 * p) * (4 ** p - 1))
        check("scalar-hs-tail", scalar_hs_tail(p) == partial + rem)
    # Finite-column lift identity: Phi(A + B*U) = W*A*U^{-1} + W*B.
    u = [[0, 0, 1], [1, 0, 0], [0, 1, 0]]
    uinv = [[0, 1, 0], [0, 0, 1], [1, 0, 0]]
    wmat = [[1, 1, 0], [0, 1, 1], [0, 0, 1]]
    amat = [[1, 2, 1], [0, 1, 1], [1, 0, 2]]
    bmat = [[3, 1, 0], [1, 0, 2], [0, 1, 0]]
    lhs = phi_lift(wmat, amat, bmat, u, uinv)
    rhs = matadd(matmul(matmul(wmat, amat), uinv), matmul(wmat, bmat))
    check("finite-lift", lhs == rhs and lhs == [[6, 2, 5], [4, 2, 3], [2, 2, 0]])
    # Finite-window weak-null witness only: disjoint translates miss a fixed test vector.
    domain, test = {-2: 3, 0: 5, 2: -1}, {-1: 4, 2: 3}
    pair = lambda x, y: sum(x.get(j, 0) * z for j, z in y.items())
    check("overlap", pair(shift(domain, 0), test) == -3)
    check("disjoint", all(pair(shift(domain, n), test) == 0 for n in (-19, -8, 8, 19)))


# End of executable mathematical model.
CHANGES = (
    ("forward-sign", "return -b, a - b", "return b, a - b"),
    ("forward-coupling", "return -b, a - b", "return -b, a + b"),
    ("inverse-sign", "return b - a, -a", "return a - b, -a"),
    ("inverse-coordinate", "return b - a, -a", "return b - a, -b"),
    ("inverse-count", "range(-n):", "range(1 - n):"),
    ("right-adjoint", "cols[(j - 1) % size]", "cols[(j + 1) % size]"),
    ("right-stationary", "cols[(j - 1) % size]", "cols[j % size]"),
    ("omit-weight", "step(cols[(j - 1) % size])", "cols[(j - 1) % size]"),
    ("residue-reversal", "seeds[r], q * period", "seeds[-1 - r], q * period"),
    ("period-factor", "seeds[r], q * period", "seeds[r], q"),
    ("orbit-direction", "seeds[r], q * period", "seeds[r], -q * period"),
    ("bad-digit", "b in (0, 1)", "b in (0, 2)"),
    ("wrong-radix", "4 * a + b", "3 * a + b"),
    ("full-clock", "(4 ** depth) // 2", "4 ** depth"),
    ("half-ancestor", "4 ** (new_depth - old_depth) + 1", "4 ** (new_depth - old_depth) + 2"),
    ("drop-prefix", "parent * 4 **", "0 * 4 **"),
    ("sign-fold", "quotient % 2 == 0", "quotient % 2 == 1"),
    ("wrong-root-order", "divmod(exp, size // 2)", "divmod(exp, size)"),
    ("glue-sum", "Q(a + b, 2)", "Q(a - b, 2)"),
    ("glue-flip", "Q(a - b, 2)", "Q(b - a, 2)"),
    ("glue-scale", "Q(a + b, 2)", "Q(a + b, 3)"),
    ("sobolev-weight", "(1 + abs(j)) ** 2", "(1 + abs(j))"),
    ("index-shift", "return {j - n: v", "return {j + n: v"),
    ("lose-left-edge", "-radius <= j <= radius", "0 <= j <= radius"),
    ("lose-right-edge", "-radius <= j <= radius", "-radius <= j < radius"),
    ("probe-sign", "dil * tick - gap", "dil * tick + gap"),
    ("probe-phase", "offset * tick + k", "offset + k"),
    ("probe-dilation", "dil * tick - gap", "tick - gap"),
    ("probe-frequency", "pos, sign = root(exp, size)", "pos, sign = root(exp + 1, size)"),
    ("missing-mode", "for k in range(size):", "for k in range(1, size):"),
    ("alias-frequency", "result[pos] += sign", "result[0] += sign"),
    ("mean-lost", "Q(sum(values), size)", "Q(0, size)"),
    ("wrong-dilation", "4 ** level * tick", "2 ** level * tick"),
    ("missing-negative", "range(-limit, limit + 1)", "range(0, limit + 1)"),
    ("missing-last", "range(-limit, limit + 1)", "range(-limit, limit)"),
    ("non-rigid-scale", "4 ** (k + 1)", "4 ** k"),
    ("non-rigid-step", "4 ** k <= n", "4 ** k < n"),
    ("scalar-base", "2 ** abs(j)", "3 ** abs(j)"),
    ("scalar-hs-denom", "return Q(2, 4 ** p - 1)", "return Q(2, 4 ** p + 1)"),
    ("finite-lift-order", "matmul(b, u)", "matmul(u, b)"),
)


def run():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    if args not in ([], ["--mutate"], ["--worker"]):
        raise SystemExit("usage: python verify.py [--mutate]")
    try:
        algebra()
    except Rejection as problem:
        print("REJECT:" + str(problem))
        return 3
    if args == ["--worker"]:
        print("PASS")
        return 0
    source = Path(__file__).read_bytes()
    text = source.decode("ascii")
    marker = "\n# End of executable mathematical model.\n"
    head, tail = text.split(marker)
    killed = []
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as tmp:
        for name, old, new in CHANGES:
            if head.count(old) != 1 or old == new:
                raise RuntimeError("unanchored mutation: " + name)
            path = Path(tmp, name + ".py")
            changed = (head.replace(old, new) + marker + tail).encode("ascii")
            path.write_bytes(changed)
            if path.read_bytes() != changed or changed == source:
                raise RuntimeError("mutation not materialized")
            proc = subprocess.run([sys.executable] + flags + [str(path), "--worker"], capture_output=True)
            if proc.returncode != 3 or not proc.stdout.startswith(b"REJECT:") or proc.stderr:
                raise RuntimeError("surviving or invalid mutation: " + name)
            killed.append((name, proc.stdout.decode("ascii").strip()[7:]))
    print("Exact finite-model checks: PASS")
    print("Physical mutations killed: %d/%d" % (len(killed), len(CHANGES)))
    for name, test in killed:
        print("%s: rejected by %s" % (name, test))
    data = json.dumps(killed, separators=(",", ":")).encode("ascii")
    print("Mutation ledger SHA-256: " + hashlib.sha256(data).hexdigest())
    print("Scope: finite rational identities only; the infinite theorem is proved in the manuscript.")
    return 0


if __name__ == "__main__":
    sys.exit(run())
