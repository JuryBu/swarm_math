"""Independent small-dimension checks; unbounded proofs are in the Lean library."""
import ast
import hashlib
import math
import sys
from pathlib import Path


class CheckError(RuntimeError):
    pass


def extremal_family(n, center):
    full = (1 << n) - 1
    low = [1 << i for i in range(n) if center & (1 << i)]
    high = [full ^ (1 << i) for i in range(n) if not center & (1 << i)]
    return tuple(sorted(low + [center] + high))


def brute_four():
    n = 4
    universe = list(range(1, 15))
    bad = set()
    for i, a in enumerate(universe):
        for j, b in enumerate(universe):
            if a == b or a & b != a:
                continue
            for k, c in enumerate(universe):
                if a & c not in (a, c) and b & c not in (b, c):
                    bad.add((1 << i) | (1 << j) | (1 << k))
    costs = [math.factorial(bin(x).count("1")) * math.factorial(n - bin(x).count("1")) for x in universe]
    best = -1
    winners = []
    legal_count = 0
    for family in range(1 << len(universe)):
        if any(family & z == z for z in bad):
            continue
        legal_count += 1
        weight = sum(w for i, w in enumerate(costs) if family & (1 << i))
        if weight > best:
            best = weight
            winners = []
        if weight == best:
            winners.append(tuple(x for i, x in enumerate(universe) if family & (1 << i)))
    return legal_count, len(bad), best, tuple(sorted(winners))


def flag_optimum(n):
    costs = [math.factorial(i) * math.factorial(n - i) for i in range(n + 1)]
    best = [0] * (n + 1)
    ways = [1] + [0] * n
    for b in range(1, n + 1):
        candidates = []
        for a in range(b):
            d = b - a
            block = max([0] + [math.comb(d, j) * costs[a + j] for j in range(1, d)])
            candidates.append(best[a] + (costs[a] if a else 0) + block)
        best[b] = max(candidates)
        ways[b] = sum(ways[a] for a, v in enumerate(candidates) if v == best[b])
    return best[n], ways[n], tuple(best[1:n]), tuple(ways[1:n])


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    sample = brute_four()
    rows = tuple((n, flag_optimum(n)) for n in range(4, 33))
    representatives = tuple(sorted(extremal_family(4, x) for x in range(1, 15) if bin(x).count("1") == 2))
    return sample, rows, representatives


# Harness routines are deliberately separate from the four production computations above.
def _require(condition, message):
    if not condition:
        raise CheckError(message)


def _oracle_four(value):
    count, triples, score, wins = value
    _require((count, triples, score) == (374, 192, 28), "literal enumeration")
    oracle = ((1, 2, 3, 7, 11), (1, 4, 5, 7, 13), (1, 8, 9, 11, 13),
              (2, 4, 6, 7, 14), (2, 8, 10, 11, 14), (4, 8, 12, 13, 14))
    _require(tuple(sorted(wins)) == oracle, "literal extremizers")
    return oracle


def _oracle_dp(n, value):
    score, ways, middle, history = value
    _require(score == math.factorial(n) + 2 * math.factorial(n - 2), "flag optimum")
    expected = math.comb(n, 2)
    _require(expected * (score - math.factorial(n)) == math.factorial(n), "reciprocal binomial")
    _require(ways == (1 if n == 4 else 2), "winning flags")
    _require(middle == tuple([0] + [j * math.factorial(n - 1) for j in range(2, n)]), "one-sided budgets")
    _require(history == (1,) * (n - 1), "proper-endpoint predecessors")


def _check_main(out):
    sample, rows, representatives = out
    oracle = _oracle_four(sample)
    _require(tuple(n for n, _ in rows) == tuple(range(4, 33)), "dimension coverage")
    for n, row in rows:
        _oracle_dp(n, row)
    _require(representatives == oracle, "canonical catalogue")


def _controls(source):
    rules = {
        "extremal_family": (("if center &", "if not center &"), ("low + [center] + high", "low + high")),
        "brute_four": (("legal_count += 1", "legal_count += 2"), ("and b & c not in", "or b & c not in")),
        "flag_optimum": (("if a else 0", "if a else 1"), ("if v == best[b]", "if v <= best[b]")),
        "main": (("range(4, 33)", "range(4, 32)"), ('count("1") == 2', 'count("1") == 1')),
    }
    tree = ast.parse(source)
    prod = {node.name: node for node in tree.body if isinstance(node, ast.FunctionDef) and not node.name.startswith("_")}
    _require(set(prod) == set(rules), "production coverage")
    for name, variants in rules.items():
        node = prod[name]
        original = ast.get_source_segment(source, node)
        _require(len(set(a for a, _ in variants)) >= 2, "distinct anchors")
        for old, new in variants:
            _require(original.count(old) == 1, "non-unique mutation anchor")
            altered = original.replace(old, new)
            scope = dict(globals())
            exec(compile(altered, "<mutation>", "exec"), scope)
            try:
                if name == "brute_four":
                    _oracle_four(scope[name]())
                elif name == "flag_optimum":
                    for n in (4, 5, 6):
                        _oracle_dp(n, scope[name](n))
                elif name == "extremal_family":
                    _require(scope[name](5, 3) == (1, 2, 3, 15, 23, 27), "canonical construction")
                else:
                    _check_main(scope[name]())
            except CheckError:
                continue
            raise CheckError("surviving mutation in " + name)
    return len(prod), sum(len(x) for x in rules.values())


def _run():
    raw = Path(__file__).read_bytes()
    _require(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw, "UTF-8/LF")
    _require(max(map(len, raw.splitlines())) <= 240, "line width")
    tree = ast.parse(raw)
    for node in ast.walk(tree):
        if isinstance(node, ast.BinOp):
            _require(not isinstance(node.op, ast.Div), "inexact division")
            if isinstance(node.op, ast.Pow):
                _require(not isinstance(node.right, ast.UnaryOp), "negative power")
        _require(not isinstance(node, ast.Assert), "optimization-sensitive check")
        if isinstance(node, ast.Constant):
            _require(type(node.value).__name__ != "flo" + "at", "inexact literal")
    data = main()
    _check_main(data)
    functions, killed = _controls(raw.decode("utf-8"))
    print("n=4 families=16384 legal=374 forbidden_masks=192 scaled_max=28 extremizers=6")
    print("n=4..32 exact flag optima, proper endpoints and winning-flag counts verified")
    print("production_functions=%d physical_source_mutations_rejected=%d" % (functions, killed))
    print("table_sha256=" + hashlib.sha256(repr(data[1]).encode("ascii")).hexdigest())


if __name__ == "__main__":
    _run()
