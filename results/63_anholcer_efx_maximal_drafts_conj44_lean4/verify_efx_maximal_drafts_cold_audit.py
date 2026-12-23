# -*- coding: utf-8 -*-
"""Independent finite audit. Python 3.9, standard library. No input files."""
import ast
import hashlib
import itertools
import math
import sys
from functools import lru_cache
from pathlib import Path


class CheckError(Exception):
    pass


# BEGIN ENGINE
@lru_cache(maxsize=None)
def peak(remaining, own, gain):
    """Max signed Borda score over linear extensions; disjoint own and gain."""
    if not remaining:
        return 0
    first = own & -own
    choices = remaining & (2 * first - 1) if first else remaining
    rank = bin(remaining).count("1")
    best = None
    while choices:
        bit = choices & -choices
        weight = int(bool(bit & gain)) - int(bool(bit & own))
        score = rank * weight + peak(remaining ^ bit, own & ~bit, gain & ~bit)
        if best is None or score > best:
            best = score
        choices ^= bit
    return best


@lru_cache(maxsize=None)
def defect(full, own, target):
    """Maximum over all deletions of a nonempty target, and all compatible ranks."""
    deletions = target
    maximum = None
    while deletions:
        gone = deletions & -deletions
        trial = peak(full, own, target ^ gone)
        if maximum is None or trial > maximum:
            maximum = trial
        deletions ^= gone
    return maximum


def universal(word, n):
    bags = [0] * n
    for t, owner in enumerate(word):
        bags[owner] |= 1 << t
    full = (1 << len(word)) - 1
    for i, own in enumerate(bags):
        for j, target in enumerate(bags):
            if i != j and target and defect(full, own, target) > 0:
                return False
    return True


def family(n, m):
    """Construct the conjectured set, never consulting the semantic engine."""
    expected = set()
    for order in itertools.permutations(range(n)):
        if m == 2 * n:
            for front in itertools.permutations(order):
                if all(front.index(a) <= k + 1 for k, a in enumerate(order)):
                    expected.add(front + order[::-1])
        elif m == 2 * n - 1:
            expected.add((order[-1],) + order[:-1] + order[-2::-1])
        else:
            raise ValueError("length outside classification")
    return expected


def census(n, m):
    """No template, symmetry or occupancy pruning on this side."""
    found = set()
    tried = 0
    for word in itertools.product(range(n), repeat=m):
        tried += 1
        if universal(word, n):
            found.add(word)
    return tried, found
# END ENGINE


# Test-only code below. This second oracle physically picks on pre-named goods.
def physical(word, profile):
    left = set(range(len(word)))
    bags = [[] for ranking in profile]
    for agent in word:
        g = max(left, key=profile[agent].__getitem__)
        left.remove(g)
        bags[agent].append(g)
    for i, values in enumerate(profile):
        mine = sum(values[g] for g in bags[i])
        for j, bag in enumerate(bags):
            if i != j:
                for omit in bag:
                    if sum(values[g] for g in bag if g != omit) > mine:
                        return False
    return True


def reference():
    # All disjoint observer/gain assignments through length four. No DP here.
    peaks = {}
    arcs = {}
    for m in range(1, 5):
        full = (1 << m) - 1
        perms = list(itertools.permutations(range(1, m + 1)))
        for own in range(full + 1):
            ps = [i for i in range(m) if own & (1 << i)]
            admissible = [p for p in perms if all(p[i] > p[j] for i in ps
                                                  for j in range(i + 1, m))]
            for gain in range(full + 1):
                if gain & own:
                    continue
                gs = [i for i in range(m) if gain & (1 << i)]
                key = (full, own, gain)
                peaks[key] = max(sum(p[i] for i in gs) - sum(p[i] for i in ps)
                                 for p in admissible)
                if gs:
                    arcs[key] = max(sum(p[i] for i in gs) - min(p[i] for i in gs)
                                    - sum(p[i] for i in ps) for p in admissible)
    # Long independent exact arc probes. With observer turns 4 and 7 (1-based)
    # the second target turn lies before, between, or after these turns.
    for os, ts in (((4, 7), (1, 2)), ((4, 7), (1, 5)), ((4, 7), (1, 8)),
                   ((), (2, 3)), ((1,), (2, 3, 8)), ((8,), (1,))):
        os = tuple(t - 1 for t in os)
        ts = tuple(t - 1 for t in ts)
        k = (255, sum(1 << t for t in os), sum(1 << t for t in ts))
        values = [sum(p[t] for t in ts) - min(p[t] for t in ts) - sum(p[t] for t in os)
                  for p in itertools.permutations(range(1, 9))
                  if all(p[t] > p[g] for t in os for g in range(t + 1, 8))]
        arcs[k] = max(values)
    phys = {}
    profiles_tested = 0
    for n, m in ((2, 4), (3, 3)):
        perms = list(itertools.permutations(range(1, m + 1)))
        for w in itertools.product(range(n), repeat=m):
            # Evaluate every profile, even after the first violation.
            outcomes = [physical(w, profile)
                        for profile in itertools.product(perms, repeat=n)]
            profiles_tested += len(outcomes)
            phys[(w, n)] = all(outcomes)
    return peaks, arcs, phys, profiles_tested


def probes(engine, ref):
    for k, v in ref[0].items():
        if engine["peak"](*k) != v:
            raise CheckError("rank optimum")
    for k, v in ref[1].items():
        if engine["defect"](*k) != v:
            raise CheckError("arc defect")
    for (w, n), truth in ref[2].items():
        if engine["universal"](w, n) != truth:
            raise CheckError("physical draft")
    trap = (0, 1, 2, 1, 2)
    chrono = (5, 4, 3, 2, 1)
    lifted = (4, 5, 3, 2, 1)
    if not physical(trap, (chrono,) * 3) or physical(trap, (chrono, chrono, lifted)):
        raise CheckError("common-ranking trap controls")
    if engine["universal"](trap, 3):
        raise CheckError("common-ranking trap oracle")
    g = engine["family"](3, 6)
    if (2, 0, 1, 2, 1, 0) not in g or (1, 2, 0, 2, 1, 0) in g or len(g) != 24:
        raise CheckError("even target template")
    h = engine["family"](3, 5)
    if (2, 0, 1, 1, 0) not in h or len(h) != 6:
        raise CheckError("odd target template")
    count, accepted = engine["census"](2, 4)
    expected = {w for (w, n), truth in ref[2].items() if n == 2 and truth}
    if count != 16 or accepted != expected:
        raise CheckError("census of two-agent physical drafts")


# Every anchor below is unique even in the entire script. Adjacent literals
# encode the anchor text in the test table without creating a second occurrence.
MUTANTS = (
    ("peak", "remaining & (2 * " "first - 1) if first else remaining", "remaining"),
    ("peak", "int(bool(bit & gain)) " "- int(bool(bit & own))",
     "int(bool(bit & gain)) + int(bool(bit & own))"),
    ("peak", "or score " "> best:", "or score < best:"),
    ("defect", "own, target " "^ gone)", "own, target)"),
    ("defect", "deletions ^= " "gone", "deletions = 0"),
    ("defect", "or trial " "> maximum:", "or trial < maximum:"),
    ("universal", "and target and " "defect(", "and own and target " "and defect("),
    ("universal", "own, target) " "> 0:", "own, target) >= 0:"),
    ("family", "front.index(a) " "<= k + 1", "front.index(a) <= k"),
    ("family", "order[:-1] + " "order[-2::-1]", "order[:-1] + order[:-1]"),
    ("census", "product(range(n), " "repeat=m):\n        tried", "product(range(n - 1), repeat=m):\n        tried"),
    ("census", "if universal(" "word, n):", "if not universal(word, n):"),
)


def mutate(source, ref):
    head = source.index("# BEGIN ENGINE\n") + len("# BEGIN ENGINE\n")
    tail = source.index("# END ENGINE\n", head)
    body = source[head:tail]
    tree = ast.parse(body)
    ranges = {node.name: (min([node.lineno] + [d.lineno for d in node.decorator_list]),
                          node.end_lineno)
              for node in tree.body if isinstance(node, ast.FunctionDef)}
    coverage = {name: set() for name in ranges}
    for name, old, new in MUTANTS:
        a, b = ranges[name]
        fragment = "\n".join(body.splitlines()[a - 1:b])
        if source.count(old) != 1 or fragment.count(old) != 1 or old == new:
            raise CheckError("ambiguous mutation: " + name + ": " + repr(old))
        ns = {"lru_cache": lru_cache, "itertools": itertools}
        exec(compile(body.replace(old, new, 1), "<mutant>", "exec"), ns)
        try:
            probes(ns, ref)
        except CheckError:
            coverage[name].add((old, new))
        else:
            raise CheckError("surviving mutant: " + name + ": " + repr(old))
    if not all(len({s for s, t in cases}) >= 2 for cases in coverage.values()):
        raise CheckError("two distinct anchor sites required for every engine function")
    if sum(map(len, coverage.values())) != len(MUTANTS):
        raise CheckError("duplicate mutant")
    return coverage


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    source = Path(__file__).read_text(encoding="utf-8")
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, (ast.Div, ast.Assert)) or (
                isinstance(node, ast.Constant) and isinstance(node.value, float)):
            raise CheckError("forbidden operation")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if not (isinstance(node.right, ast.Name) and node.right.id in ("m", "n")):
                raise CheckError("unchecked exponent")
    ref = reference()
    probes(globals(), ref)
    print("Literal oracles: peak={} arc={} draft_words={} full_profiles={}".format(
        len(ref[0]), len(ref[1]), len(ref[2]), ref[3]))
    coverage = mutate(source, ref)
    print("Independent mutants: " + ", ".join(k + "=" + str(len(coverage[k]))
                                              for k in sorted(coverage)))
    for n in (3, 4):
        for m in (2 * n - 1, 2 * n):
            count, actual = census(n, m)
            expected = family(n, m)
            target = math.factorial(n) * ((1 << (n - 1)) if m == 2 * n else 1)
            missing = expected - actual
            surplus = actual - expected
            if count != n ** m or missing or surplus or len(actual) != target:
                raise CheckError("word set/count mismatch n={} m={} missing={} surplus={}".format(
                    n, m, sorted(missing)[:1], sorted(surplus)[:1]))
            digest = hashlib.sha256(b"".join(bytes(w) for w in sorted(actual))).hexdigest()
            print("n={} m={} trials={} accepted={} missing={} surplus={} SHA256={}".format(
                n, m, count, len(actual), len(missing), len(surplus), digest))
    print("PASS")


if __name__ == "__main__":
    main()
