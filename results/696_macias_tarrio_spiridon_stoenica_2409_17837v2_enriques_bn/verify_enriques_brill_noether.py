"""Exact numerical checks for the two-node construction, not a geometric proof."""

import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile


PAIRS = tuple("".join(p) for p in itertools.combinations("123456", 2))
NODES = ("0",) + PAIRS
MATES = ("456", "3", "2", "156", "146", "236", "1", "256", "246",
         "136", "356", "346", "126", "6", "5", "4")
THETA = dict(zip(NODES, MATES))
WITNESS = ("0", "14")


def need(ok, why):
    if not ok:
        raise ValueError("check: " + why)


def incidence(node, trope):
    if node == "0":
        return int(len(trope) == 1)
    if len(trope) == 1:
        return int(trope in node)
    overlap = len(set(node).intersection(trope))
    return int(overlap in (0, 2))


def dot_nodes(a, b):
    return -2 if a == b else 0


def half(n):
    need(n % 2 == 0, "even")
    return n // 2


def data(pair):
    a, b = pair
    u = tuple(pair)
    on_cover = sum(dot_nodes(i, j) for i in u for j in u)
    mutual = sum(incidence(i, THETA[j]) for i in u for j in u)
    downstairs = on_cover + mutual
    chern_two = half(downstairs - on_cover)
    chi_cover = 2 + half(on_cover)
    chi_bundle = 2 + half(downstairs) - chern_two
    delta = 4 * chern_two - downstairs
    expected = delta - 3
    euler_end = 4 - delta
    return on_cover, mutual, downstairs, chern_two, chi_cover, chi_bundle, delta, expected, euler_end


def extension_numbers():
    square = data(WITNESS)[2]
    chi_inverse = 1 + half(square)
    h0_inverse = 0
    h2_inverse = 1
    h1_inverse = h0_inverse + h2_inverse - chi_inverse
    projective_dimension = h1_inverse - 1
    euler_end = data(WITNESS)[-1]
    simple = 1
    unobstructed_ext_two = 0
    tangent = simple + unobstructed_ext_two - euler_end
    return chi_inverse, h1_inverse, projective_dimension, tangent


def divisors_above_sum():
    divisors = set(itertools.product((0, 1), repeat=2))
    swap = {d: tuple(1 - x for x in d) for d in divisors}
    need(all(swap[d] != d and swap[swap[d]] == d for d in divisors), "free deck action")
    return len(divisors), len({min(d, swap[d]) for d in divisors})


def test():
    need(len(THETA) == len(set(THETA.values())) == 16, "bijection")
    need(THETA["0"] == "456" and THETA["14"] == "156", "specified switch")
    for u in NODES:
        need(incidence(u, THETA[u]) == 0, "no intersection with mate")
        need(sum(incidence(u, t) for t in MATES) == 6, "six tropes per node")
        need(sum(incidence(v, THETA[u]) for v in NODES) == 6, "six nodes per trope")
        for v in NODES:
            need(incidence(u, THETA[v]) == incidence(v, THETA[u]), "deck symmetry")
    good = 0
    bad = 0
    for a, b in itertools.combinations(NODES, 2):
        x = incidence(a, THETA[b])
        v = data((a, b))
        need(v == (-4, 2*x, -4+2*x, x, 0, 0, 4+2*x, 1+2*x, -2*x), "pair invariants")
        if x:
            bad += 1
        else:
            good += 1
    for a in NODES:
        need(data((a, a)) == (-8, 0, -8, 0, -2, -2, 8, 5, -4), "double node")
    need((good, bad) == (72, 48), "edge counts")
    need(WITNESS == ("0", "14"), "named witness")
    need(data(WITNESS) == (-4, 0, -4, 0, 0, 0, 4, 1, 0), "witness")
    need(extension_numbers() == (-1, 2, 1, 1), "extension and tangent")
    need(divisors_above_sum() == (4, 2), "possible fixed pushforwards")


# Each replacement changes one expression in the working mathematical implementation.
CHANGES = (
    ('return int(len(trope) == 1)', 'return int(len(trope) == 3)'),
    ('return int(trope in node)', 'return int(trope not in node)'),
    ('return int(overlap in (0, 2))', 'return int(overlap == 2)'),
    ('len(set(node).intersection(trope))', 'len(set(node).union(trope))'),
    ('return -2 if a == b else 0', 'return -1 if a == b else 0'),
    ('return -2 if a == b else 0', 'return -2 if a == b else 1'),
    ('return n // 2', 'return n // 4'),
    ('on_cover + mutual', 'on_cover - mutual'),
    ('half(downstairs - on_cover)', 'half(downstairs + on_cover)'),
    ('2 + half(on_cover)', '1 + half(on_cover)'),
    ('2 + half(downstairs) - chern_two', '2 + half(downstairs) + chern_two'),
    ('4 * chern_two - downstairs', '3 * chern_two - downstairs'),
    ('expected = delta - 3', 'expected = delta - 2'),
    ('euler_end = 4 - delta', 'euler_end = 4 + delta'),
    ('chi_inverse = 1 + half(square)', 'chi_inverse = 2 + half(square)'),
    ('h0_inverse = 0', 'h0_inverse = 1'),
    ('h2_inverse = 1', 'h2_inverse = 0'),
    ('h0_inverse + h2_inverse - chi_inverse', 'h0_inverse + h2_inverse + chi_inverse'),
    ('projective_dimension = h1_inverse - 1', 'projective_dimension = h1_inverse'),
    ('simple = 1', 'simple = 2'),
    ('unobstructed_ext_two = 0', 'unobstructed_ext_two = 1'),
    ('repeat=2', 'repeat=3'),
    ('tuple(1 - x for x in d)', 'tuple(x for x in d)'),
    ('sum(incidence(i, THETA[j])', 'sum(incidence(i, THETA[i])'),
)


def mode_flags():
    need(sys.flags.optimize <= 1, "supported optimization")
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-O")
    return flags


def mutate():
    source = Path(__file__).read_bytes().decode("ascii")
    body, tail = source.split("# Each replacement", 1)
    flags = mode_flags()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath("variant.py")
        for old, new in CHANGES:
            need(body.count(old) == 1, "unique replacement")
            changed = body.replace(old, new) + "# Each replacement" + tail
            need(sum(x != y for x, y in zip(changed.splitlines(), source.splitlines())) == 1, "one line")
            path.write_bytes(changed.encode("ascii"))
            env = dict(os.environ, EXPECT_MODE=",".join(flags))
            p = subprocess.run([sys.executable, *flags, str(path), "--child"], capture_output=True, env=env)
            need(p.returncode == 31 and p.stdout == b"" and p.stderr.startswith(b"check: "), "math rejection")
    print("physical one-line mathematical mutants rejected: %d/%d" % (len(CHANGES), len(CHANGES)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    if args == ["--child"]:
        if os.environ.get("EXPECT_MODE") != ",".join(mode_flags()):
            raise SystemExit(32)
        try:
            test()
        except ValueError as exc:
            print(str(exc), file=sys.stderr)
            raise SystemExit(31)
        return
    need(args in ([], ["--mutate"]), "arguments")
    test()
    print("distinct node pairs: 72 disjoint-orbit and 48 intersecting-orbit; 16 double-node controls")
    print("witness: D^2=-4, D.theta(D)=0, c1^2=-4, c2=0, chi=0, delta=4, expected=1")
    print("inverse determinant: chi=-1, h1=2; extension P^1; nonfixed stable tangent dimension=1")
    print("four lifts, two deck orbits; geometry and stability are proved in the text")
    if args:
        mutate()


if __name__ == "__main__":
    main()
