#!/usr/bin/env python3
"""Deterministic finite regression checks; not a proof of the universal statements."""
import ast
import itertools
import math
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="strict", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", errors="strict", newline="\n")


class CheckError(Exception):
    pass


# MODEL BEGIN
def mul4(a, b):
    """GF(4), bit basis 1,w with w*w=w+1."""
    result = 0
    for _ in range(2):
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & 4:
            a ^= 7
    return result


def plus(left, right):
    """Canonical sparse terms (y exponent, t exponent, coefficient)."""
    terms = {(i, j): c for i, j, c in left}
    for i, j, c in right:
        terms[i, j] = terms.get((i, j), 0) ^ c
    return tuple(sorted((i, j, c) for (i, j), c in terms.items() if c))


def times(left, right):
    terms = {}
    for i, j, c in left:
        for m, n, d in right:
            key = (i + m, j + n)
            terms[key] = terms.get(key, 0) ^ mul4(c, d)
    return tuple(sorted((i, j, c) for (i, j), c in terms.items() if c))


def unit_box(seed, target, width, radius):
    """Exact rational identities in a BOX, by a single common denominator."""
    one = ((0, 0, 1),)
    shift = plus(((0, 1, 1),), seed)
    shifts = [one]
    for _ in range(2 * radius):
        shifts.append(times(shifts[-1], shift))
    common = times(((0, radius, 1),), shifts[radius])
    goal = times(target, common)
    index = {}
    for c, m, j, k in itertools.product(
        range(1, 4), range(-width, width + 1),
        range(-radius, radius + 1), range(-radius, radius + 1)
    ):
        poly = times(((m, j + radius, c),), shifts[k + radius])
        index.setdefault(poly, []).append((c, m, j, k))
    return {(a, b) for poly, tags in index.items() for a in tags
            for b in index.get(plus(poly, goal), ())}


def edge_row(d):
    """Polynomial t**d + (t+1)**d in coefficient bits over GF(2)."""
    value = 1
    for _ in range(d):
        value = (value << 1) ^ value
    return value ^ (1 << d)


def pairing(k, m):
    diagonal = k + m
    return (diagonal * (diagonal + 1)) // 2 + m


def is_two_good(residues, primes):
    """Residue-field criterion only, not clarity in a disconnected quotient."""
    return all(p != 2 or x % p == 0 for x, p in zip(residues, primes))
# MODEL END


def require(condition, label):
    if not condition:
        raise CheckError(label)


def verify_examples():
    table = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
    require(all(mul4(i, j) == table[i][j] for i, j in itertools.product(range(4), repeat=2)),
            "field table")
    one = ((0, 0, 1),)
    x = ((1, 0, 1),)
    t = ((0, 1, 1),)
    lock = ((0, 0, 1), (1, 0, 1))
    require(plus(x, x) == () and plus(x, one) == lock, "support and cancellation")
    require(times(((2, 3, 2),), ((-1, 2, 3),)) == ((1, 5, 1),), "mixed product")
    require(times(lock, lock) == ((0, 0, 1), (2, 0, 1)), "collision in product")
    # Direct Laurent test without using the rational-box solver.
    support = {((n, 0, c),) for n in range(-8, 9) for c in (1, 2, 3)}
    actual = {(u, v) for u in support for v in support if plus(u, v) == lock}
    require(actual == {(one, x), (x, one)}, "base Laurent witnesses")
    for d in range(1, 257):
        bits = sum((math.comb(d, i) & 1) << i for i in range(d))
        require(edge_row(d) == bits, "binomial row")
        require((bits == 1) == ((d & (d - 1)) == 0), "constant row iff dyadic")
    n = 0
    for level in range(128):
        for m in range(level + 1):
            k = level - m
            require(pairing(k, m) == n and n >= k, "diagonal schedule")
            n += 1
    require(is_two_good((0, 1), (2, 3)), "split residues allowed")
    require(not is_two_good((1, 0), (2, 3)), "binary nonzero obstruction")
    # Three different seeds: two not sums in the Laurent base; one already a sum.
    seeds = (((0, 0, 3), (1, 0, 2), (2, 0, 1)),
             ((0, 0, 1), (1, 0, 1), (2, 0, 1), (3, 0, 1)),
             ((0, 0, 1), (2, 0, 1)))
    checks = 0
    for seed in seeds:
        value = 0
        for _, _, c in seed:
            value ^= c
        require(value == 0, "seed evaluation")
        for scalar in (1, 2, 3):
            target = times(((0, 0, scalar),), lock)
            e, f = (scalar, 0, 0, 0), (scalar, 1, 0, 0)
            require(unit_box(seed, target, 2, 2) == {(e, f), (f, e)}, "signed box lock")
            checks += 1
        new = ((1, 0, 1, 0), (1, 0, 0, 1))
        require(new in unit_box(seed, seed, 2, 2), "actual new unit pair")
        checks += 1
    # If the no-associate hypothesis is dropped, a genuinely new residue appears.
    associate = times(((0, 0, 2),), lock)
    wrong = ((3, 0, 1, 0), (3, 0, 0, 1))
    require(wrong in unit_box(associate, lock, 2, 2), "associate control")
    checks += 1
    # With seed=0 the two inverted factors coincide; this is NOT a free exponent frame.
    collisions = unit_box((), lock, 2, 2)
    require(((1, 0, -1, 1), (1, 1, 0, 0)) in collisions, "coincident factors control")
    checks += 1
    # With seed=1 the proposed evaluation t=1 kills t+1 and cannot extend.
    require(plus(one, one) == () and times(t, one) == t, "unit seed control")
    # Non-square log-derivative difference and Frobenius descent: a univariate slice.
    def bits_product(a, b):
        s = 0
        while b:
            if b & 1:
                s ^= a
            b >>= 1
            a <<= 1
        return s

    def differential(a):
        return sum(((a >> i) & 1) << (i - 1) for i in range(1, a.bit_length(), 2))

    def square(a):
        return bits_product(a, a)

    monomials = {(j, k): ((edge_row(k) ^ (1 << k)) << j)
                 for j in range(7) for k in range(7)}
    pairs = 0
    for (j, k), u in monomials.items():
        for (r, s), w in monomials.items():
            det = bits_product(differential(u), w) ^ bits_product(differential(w), u)
            same = ((j ^ r) & 1) == 0 and ((k ^ s) & 1) == 0
            require((det == 0) == same, "parity versus derivative minor")
            target = u ^ w
            if det:
                # Clear the log denominators in u=(target' + g_w target)/(g_u+g_w).
                first, second = monomials[j & 1, k & 1], monomials[r & 1, s & 1]
                denominator = bits_product(differential(first), second) ^ bits_product(differential(second), first)
                numerator = bits_product(differential(target), second) ^ bits_product(differential(second), target)
                require(denominator != 0 and bits_product(numerator, first) == bits_product(u, denominator),
                        "unique recovery from target and parity frames")
            elif target:
                frame = monomials[j & 1, k & 1]
                a = monomials[j // 2, k // 2]
                b = monomials[r // 2, s // 2]
                require(target == bits_product(frame, square(a ^ b)), "same-parity descent")
            pairs += 1
    base = 7  # t*t+t+1 has simple roots away from 0 and 1.
    for i in range(4):
        require(base.bit_length() - 1 == 2 << i, "square-tower degree")
        if i:
            require(differential(base) == 0, "derivative vanishes after squaring")
        base = square(base)
    # Check semilocal residue-sum rule in both reduced and nonreduced quotients.
    cases = [(2,), (4,), (8, 9), (2, 4, 3), (5, 9)]
    locations = 0
    for moduli in cases:
        primes = tuple(next(p for p in (2, 3, 5) if v % p == 0) for v in moduli)
        ring = tuple(itertools.product(*(range(v) for v in moduli)))
        units = [a for a in ring if all(math.gcd(x, v) == 1 for x, v in zip(a, moduli))]
        sums = {tuple((i + j) % v for i, j, v in zip(a, b, moduli)) for a in units for b in units}
        for a in ring:
            require((a in sums) == is_two_good(a, primes), "CRT unit sums")
            locations += 1
    # Local control: two copies of the dual numbers over GF(4) glued over GF(4).
    # A triple (c,v,w) represents (c+ve,c+we), e*e=0.
    triples = tuple(itertools.product(range(4), repeat=3))
    zero, identity = (0, 0, 0), (1, 0, 0)

    def product(a, b):
        c, v, w = a
        d, h, k = b
        return (table[c][d], table[c][h] ^ table[v][d], table[c][k] ^ table[w][d])

    units = {a for a in triples if any(product(a, b) == identity for b in triples)}
    idem = {a for a in triples if product(a, a) == a}
    regular = {a for a in triples if any(product(product(a, b), a) == a for b in units)}
    sums = {tuple(i ^ j for i, j in zip(a, b)) for a in units for b in units}
    require(idem == {identity, zero} and regular == units | {zero}, "fiber idempotents/regular")
    require(units == {a for a in triples if a[0] != 0}, "fiber units")
    require(all((0, v, 0) in sums and (0, 0, v) in sums for v in range(4)), "clear axes")
    require(sums == set(triples), "local fiber is a positive control, not the counterexample")
    return n, checks, pairs, locations, len(triples)


# Test infrastructure, not additional production routines.
REPLACEMENTS = {
    "mul4": (("result ^= a", "result ^= 0"), ("a ^= 7", "a ^= 6")),
    "plus": (("terms.get((i, j), 0) ^ c", "terms.get((i, j), 0) | c"),
             ("for i, j, c in right:", "for i, j, c in ():")),
    "times": (("key = (i + m, j + n)", "key = (i + m, j - n)"),
              ("^ mul4(c, d)", "| mul4(c, d)")),
    "unit_box": (("shifts[k + radius]", "shifts[radius]"),
                 ("index.get(plus(poly, goal), ())", "index.get(plus(poly, poly), ())")),
    "edge_row": (("value = (value << 1) ^ value", "value = (value << 1) | value"),
                 ("return value ^ (1 << d)", "return value ^ (2 << d)")),
    "pairing": (("diagonal = k + m", "diagonal = k + k"),
                ("// 2 + m", "// 2 + k")),
    "is_two_good": (("p != 2 or", "p == 2 or"), ("x % p == 0", "x % p != 0")),
}


def run_mutations(source):
    start = "# MODEL " + "BEGIN"
    stop = "# MODEL " + "END"
    require(source.count(start) == source.count(stop) == 1, "model sentinels")
    body = source.split(start, 1)[1].split(stop, 1)[0]
    defs = {n.name: ast.get_source_segment(body, n) for n in ast.parse(body).body
            if isinstance(n, ast.FunctionDef)}
    require(set(defs) == set(REPLACEMENTS), "complete function coverage")
    used = set()
    for label, edits in REPLACEMENTS.items():
        require(len(edits) >= 2, "two destructive edits per routine")
        for old, new in edits:
            require(old != new and old not in used and body.count(old) == 1 and old in defs[label],
                    "ambiguous destructive anchor")
            used.add(old)
            namespace = {"itertools": itertools}
            exec(compile(body.replace(old, new), "<changed model>", "exec"), namespace)
            # Real modified Python function bodies; only a CheckError counts as a kill.
            changed = dict(globals())
            changed.update({k: namespace[k] for k in defs})
            trial = type(verify_examples)(verify_examples.__code__, changed)
            try:
                trial()
            except CheckError:
                continue
            raise CheckError("surviving mutation: " + label + ": " + old)
    return len(used)


def main():
    raw = Path(__file__).read_bytes()
    require(b"\r" not in raw and raw.endswith(b"\n"), "LF-only source")
    source = raw.decode("utf-8", errors="strict")
    nodes = tuple(ast.walk(ast.parse(source)))
    require(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in nodes),
            "float literal")
    require(not any(isinstance(n, (ast.Div, ast.Assert)) for n in nodes), "division or assertion")
    require(not any(isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow) for node in nodes),
            "no exponentiation AST nodes, hence no negative exponents")
    schedule, boxes, derivatives, residues, fibers = verify_examples()
    kills = run_mutations(source)
    print("exact finite checks: base Laurent pairs=2; binomial rows=256; signed unit boxes=" + str(boxes))
    print("schedule positions=%d; parity/derivative pairs=%d; CRT points=%d; finite fiber points=%d"
          % (schedule, derivatives, residues, fibers))
    print("model functions=%d; unique destructive CheckError kills=%d; PASS" % (len(REPLACEMENTS), kills))
    print("Finite tests are regressions, not a proof of the infinite tower.")


if __name__ == "__main__":
    main()
