"""Exact independent arithmetic replay; Python 3.9 stdlib."""
import ast
import itertools
import math
import sys
from pathlib import Path


class CheckError(Exception):
    pass


def weights(nodes, degrees, multiple):
    rows = []
    for node in nodes:
        poly = [1]
        den = 1
        for peer in nodes:
            if peer != node:
                poly = [u - peer * v for u, v in zip([0] + poly, poly + [0])]
                den *= node - peer
        if multiple % den:
            raise CheckError("normalizer")
        rows.append([poly[e] * (multiple // den) for e in degrees])
    return rows


def evaluate(nodes, nums, indices):
    value = 0
    for node, ws in zip(nodes, nums):
        term = ws[indices[-1]]
        for digit in indices[:-1]:
            term *= pow(node, digit)
        value += term
    return value


def matrix_rank(matrix):
    rows = [row[:] for row in matrix]
    rank = 0
    for col in range(len(rows[0])):
        lead = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if lead is None:
            continue
        rows[rank], rows[lead] = rows[lead], rows[rank]
        for i in range(rank + 1, len(rows)):
            a, b = rows[rank][col], rows[i][col]
            if b:
                row = [a * x - b * y for x, y in zip(rows[i], rows[rank])]
                g = 0
                for x in row:
                    g = math.gcd(g, x)
                rows[i] = [x // (g or 1) for x in row]
        rank += 1
    return rank


def cyclo_power(n):
    row = (1, 0, 0, 0)
    for _ in range(n):
        a, b, c, d = row
        row = (-d, a + d, b - d, c + d)
    return row


# A separate oracle for each production function. Mutation scope is these four
# functions; test harness, fixtures and mutation driver do not count as algorithms.
def check(ok, message):
    if not ok:
        raise CheckError(message)


def samples(env):
    check(env["weights"]([0, 1, 2], [0, 1, 2], 2) ==
          [[2, -3, 1], [0, 4, -2], [0, -1, 1]], "weights")
    check(env["evaluate"]([2, 3], [[4, 5], [7, 11]], [1, 2, 1]) == 337,
          "product")
    check(env["matrix_rank"]([[2, 1, 3], [4, 2, 6], [0, 1, 1]]) == 2, "rank")
    check(env["cyclo_power"](0) == (1, 0, 0, 0) and
          env["cyclo_power"](4) == (-1, 1, -1, 1), "cyclotomic")


def mutation_suite():
    text = Path(__file__).read_text(encoding="utf-8")
    chunks = {n.name: ast.get_source_segment(text, n) for n in ast.parse(text).body
              if isinstance(n, ast.FunctionDef)}
    rules = {
        "weights": [("u - peer" + " * v", "u + peer * v"),
                    ("den *= node" + " - peer", "den *= abs(node - peer)")],
        "evaluate": [("term = ws" + "[indices[-1]]", "term = ws[0]"),
                     ("value += " + "term", "value -= term")],
        "matrix_rank": [("a * x - " + "b * y", "a * x + b * y"),
                        ("rank " + "+= 1", "rank += 0")],
        "cyclo_power": [("row = (1, " + "0, 0, 0)", "row = (0, 1, 0, 0)"),
                        ("b - d, " + "c + d", "b + d, c + d")]}
    harness = {"samples", "check", "mutation_suite", "main", "full_run"}
    check(set(chunks) - harness == set(rules), "uncovered function")
    for name, changes in rules.items():
        for old, new in changes:
            check(chunks[name].count(old) == 1 and text.count(old) == 1, "anchor")
            env = dict(globals())
            exec(compile(chunks[name].replace(old, new), "<mutation>", "exec"), env)
            try:
                samples(env)
            except CheckError:
                continue
            raise CheckError("survived " + name + ": " + old)


def full_run():
    cp = list(range(16))
    sy = list(range(-9, 0)) + list(range(1, 10))
    den = math.factorial(15)
    symden = math.factorial(18)
    crow = weights(cp, [9, 8, 7, 6], den)
    srow = weights(sy, [9], symden)
    check(all(r[0] for r in srow), "all signed weights")
    support = 0
    for digits in itertools.product(range(4), repeat=6):
        val = int(sum(digits) == 9)
        support += val
        check(evaluate(cp, crow, digits) == den * val, "ordered CP")
        check(evaluate(sy, srow, digits + (0,)) == symden * val, "ordered signed")
    check(support == 580, "support")
    triples = list(itertools.product(range(4), repeat=3))
    flatten = [[int(sum(i) + sum(j) == 9) for j in triples] for i in triples]
    check(matrix_rank(flatten) == 10, "3|3")
    for ell in itertools.product([-1, 0, 1], repeat=4):
        if any(ell):
            m = [[sum(v for i, v in enumerate(ell) if i + a + b == 9)
                  for b in range(10)] for a in range(7)]
            check(matrix_rank(m) == 7, "2|3")
    for s in range(19):
        terms = [cyclo_power(j * (s + 1)) for j in range(10)]
        check(tuple(map(sum, zip(*terms))) == (10 * (s == 9), 0, 0, 0), "root filter")
    print("ordered=4096 support=580 cp16=4096 sym18=4096 weights_nonzero=18")
    print("flat=10 contractions=80 cyclotomic_moments=19")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    samples(globals())
    full_run()
    mutation_suite()
    print("production=4 mutants_CheckError=8 CORE_VERIFIED_PARTIAL")


if __name__ == "__main__":
    main()
