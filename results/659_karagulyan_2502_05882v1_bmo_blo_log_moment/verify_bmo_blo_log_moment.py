from fractions import Fraction as Q
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failed(Exception):
    pass


def ck(test, tag):
    if not test:
        raise Failed(tag)


def avg(vals, w):
    return Q(sum(x * mu for x, mu in zip(vals, w)), sum(w))


def norms(vals, w):
    a = avg(vals, w)
    mad = avg([abs(x - a) for x in vals], w)
    lower = a - min(vals)
    return mad, lower


def p(k):
    return Q(1, 2 * k * (k + 1))


def tail(k):
    return Q(1, 2 * k)


def density(k):
    return Q(p(k), 2 ** k)


def euclid(n):
    core = Q(1, 2)
    cum = sum(p(k) for k in range(1, n + 1))
    ck(core + cum + tail(n + 1) == 1, "mass")
    for k in range(1, n + 1):
        ck(tail(k) - tail(k + 1) == p(k), "shell probability")
        ck(density(k) * 2 ** k == p(k), "Lebesgue shell")
        ck(density(k) >= density(k + 1), "radial decrease")
    capped = sum(p(k) * min(n, k - 1) for k in range(1, n + 2)) + n * tail(n + 2)
    pair_bound = core * capped
    harmonic = sum(Q(1, i) for i in range(2, n + 2))
    ck(pair_bound == Q(harmonic, 4), "capped log-pair integral")
    return pair_bound


def tent(z, n):
    return max(0, n - abs(z))


def block_audit(n):
    # |x| is sampled on a uniform integer lattice; audit every contiguous block.
    vals = [tent(abs(x).bit_length() - 1 - 3, n) if x else 0 for x in range(-48, 49)]
    ck(vals[48] == 0 and vals[56] == n and vals[64] == n - 1, "log tent")
    cnt = 0
    largest = Q(0)
    for i in range(len(vals)):
        total = 0
        lo = vals[i]
        for j in range(i, len(vals)):
            total += vals[j]
            lo = min(lo, vals[j])
            length = j + 1 - i
            numerator = sum(abs(length * v - total) for v in vals[i:j + 1])
            mad = Q(numerator, length * length)
            lower = Q(total, length) - lo
            ck(mad <= 2 * lower and mad <= 12, "lattice MAD")
            largest = max(largest, mad)
            cnt += 1
    ck(cnt == 4753 and largest == Q(168, 169), "lattice all intervals")
    return cnt


def finite_tree(d):
    # A complete depth-d subtree realizes precisely the target ancestral chain;
    # all off-chain nodes have constant input. Weights 2^-d cancel in averages.
    vals = [d if i == 0 else d - i.bit_length() for i in range(2 ** d)]
    ck(vals[:4] == [d, d - 1, d - 2, d - 2], "prefix lengths")
    inp = Q(0)
    low = Q(0)
    checked = 0
    for h in range(d + 1):
        width = 2 ** (d - h)
        for i in range(0, len(vals), width):
            seq = vals[i:i + width]
            bmo, blo = norms(seq, [1] * width)
            ck(blo <= 1 and bmo <= 2, "all tree balls")
            inp = max(inp, bmo)
            low = max(low, blo)
            checked += 1
    ck(low == 1 - Q(1, 2 ** d) and checked == 2 ** (d + 1) - 1, "rounded BLO")
    outputs = []
    for h in range(d + 1):
        w = 2 ** (d - h)
        base = 1 - sum(p(j) for j in range(1, h + 1))
        weights = [Q(base, w)] * w
        for j in range(1, h + 1):
            width = w * 2 ** (j - 1)
            weights.extend([Q(p(j), width)] * width)
        ck(len(weights) == len(vals) and sum(weights) == 1, "kernel normalization")
        value = avg(vals, weights)
        expected = base * (h + 1 - Q(1, w))
        expected += sum(p(j) * (h - j) for j in range(1, h + 1))
        ck(value == expected, "actual kernel integral")
        outputs.append(value)
    # Good sibling can use its compact singleton or any common ancestor.
    bad = max(outputs)
    good = max([d - 1] + outputs[:-1])
    ck(all(bad >= v for v in outputs), "supremum comparison")
    delta = good - bad
    split = d // 2
    loss = min(Q(d - split - 1), sum(j * p(j) for j in range(1, split + 1)))
    ck(bad <= d - loss and delta >= loss - 1, "all-scale lower gap")
    a, b = norms([bad, good], [1, 1])
    ck(a == b == Q(abs(delta), 2), "sibling oscillations")
    return checked, inp, low, bad, good


def analytic_constants():
    # Continuum all real intervals: 1/ln(2) <= 2 by integral of 1/t on [1,2].
    inv_ln2_bound = 2
    near_reference = 3 * inv_ln2_bound
    all_interval_bmo = 2 * near_reference
    unit_cost = inv_ln2_bound
    ck((near_reference, all_interval_bmo, unit_cost) == (6, 12, 2), "all-interval constants")
    # For N=2^m: sum_{j=2}^{N+1} 1/j >= m/2 by disjoint geometric blocks.
    for m in [8, 64, 256, 1024]:
        blocks = [(1 << j, 1 << (j + 1)) for j in range(m)]
        lower = sum(Q(hi - lo, hi) for lo, hi in blocks)
        ck(blocks[0][0] == 1 and blocks[-1][1] == 2 ** m, "block endpoints")
        ck(all(blocks[j][1] == blocks[j + 1][0] for j in range(m - 1)), "no missing interval")
        ck(lower == Q(m, 2), "harmonic block masses")
        floor_gap = Q(m, 8) - unit_cost
        ck(floor_gap == Q(m - 16, 8), "continuum BLO gap")
    tree_depth = 2 ** 513
    split = tree_depth // 2
    blocks = [(1 << j, 1 << (j + 1)) for j in range(512)]
    ck(blocks[-1][1] <= split + 1, "tree blocks fit")
    partial = sum(Q(hi - lo, 2 * hi) for lo, hi in blocks)
    tree_loss = min(tree_depth - split - 1, partial)
    ck(Q(tree_loss - 1, 2) == Q(127, 2), "symbolic sibling gap")
    return floor_gap


def run():
    bounds = [euclid(k) for k in [1, 2, 3, 8, 24, 64]]
    ck(bounds[0] == Q(1, 8) and bounds[1] == Q(5, 24), "first two levels")
    print("dyadic tail: normalized; capped independent-pair bound = (H_(N+1)-1)/4")
    cnt = block_audit(3)
    print("lattice intervals", cnt)
    for d in [4, 7, 10]:
        print("tree(depth,balls,BMO,BLO,bad,good)", d, *finite_tree(d))
    print("real intervals: uniform input BMO <= 12; output BLO at N=2^1024 >=", analytic_constants())


CHANGES = [
    ("return Q(1, 2 * k * (k + 1))", "return Q(1, 2 * k * (k + 2))"),
    ("return Q(1, 2 * k)", "return Q(1, 3 * k)"),
    ("return Q(p(k), 2 ** k)", "return Q(p(k), 2 ** (k + 1))"),
    ("core = Q(1, 2)", "core = Q(1, 3)"),
    ("pair_bound = core * capped", "pair_bound = capped"),
    ("return max(0, n - abs(z))", "return max(0, n - max(0, z))"),
    ("mad = Q(numerator, length * length)", "mad = Q(numerator, length)"),
    ("lower = a - min(vals)", "lower = max(vals) - a"),
    ("return Q(sum(x * mu for x, mu in zip(vals, w)), sum(w))", "return Q(sum(vals), len(vals))"),
    ("base = 1 - sum(p(j) for j in range(1, h + 1))", "base = 1 - sum(p(j) for j in range(1, h))"),
    ("width = w * 2 ** (j - 1)", "width = w * 2 ** j"),
    ("expected = base * (h + 1 - Q(1, w))", "expected = base * h"),
    ("bad = max(outputs)", "bad = min(outputs)"),
    ("near_reference = 3 * inv_ln2_bound", "near_reference = 2 * inv_ln2_bound"),
    ("floor_gap = Q(m, 8) - unit_cost", "floor_gap = Q(m, 4) - unit_cost"),
]


def mutants():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    flags = ["-B", "-S"]
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    for idx, (old, new) in enumerate(CHANGES):
        where = [i for i, line in enumerate(lines) if line.strip() == old]
        ck(len(where) == 1, "unique physical line")
        alt = lines[:]
        pos = where[0]
        alt[pos] = alt[pos].replace(old, new)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder, "mutant.py")
            path.write_bytes("".join(alt).encode("ascii"))
            argv = [sys.executable] + flags + [os.fspath(path), "--child", str(sys.flags.optimize)]
            result = subprocess.run(argv,
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
        ck(result.returncode == 7 and result.stderr.startswith(b"CHECK: ")
           and result.stderr.count(b"\n") == 1, "mathematical mutant survived: " + str(idx + 1))
    print("physical mathematical mutants rejected:", len(CHANGES))


if __name__ == "__main__":
    try:
        if "--child" in sys.argv:
            ok = sys.flags.dont_write_bytecode and sys.flags.no_site
            if not ok or sys.flags.optimize != int(sys.argv[-1]):
                sys.exit(19)
        run()
        if "--mutate" in sys.argv:
            mutants()
    except Failed as e:
        print("CHECK:", str(e), file=sys.stderr)
        sys.exit(7)
