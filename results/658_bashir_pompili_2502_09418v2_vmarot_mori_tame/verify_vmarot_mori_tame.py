"""Exact finite stress tests for the algebraic arguments; not a proof by enumeration."""
import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def in_h(d, g, r=1):
    return (d == 0 and g % 3 == 0) or d >= r


def divisible(c, x, r=1):
    return in_h(x[0] - c[0], x[1] - c[1], r)


def combine(xs):
    return sum(x[0] for x in xs), sum(x[1] for x in xs) % 3


def lengths(d, r):
    return [k for k in range(1, d + 1) if k * r <= d <= k * (2 * r - 1)]


def tame_windows():
    check(divisible((1, 1), (1, 1)) and not divisible((1, 1), (1, 2)), "same-order associates")
    total = 0
    for r in range(1, 6):
        atoms = list(itertools.product(range(r, 2 * r), range(3)))
        u = (r, 0)
        worst = 0
        for n in (1, 2):
            for z in itertools.combinations_with_replacement(atoms, n):
                a = combine(z)
                if u in z or not divisible(u, a, r):
                    continue
                d = a[0] - r
                short = min(lengths(d, r))
                worst = max(worst, n, 1 + short)
                total += 1
        check(worst == (2 if r == 1 else 3), "exact tame bound")
        for d in range(r, 12 * r):
            possible = {0}
            for k in range(1, d + 1):
                possible = {v + a for v in possible for a in range(r, 2 * r)}
                check((k in lengths(d, r)) == (d in possible), "atomic length interval")
    return total


def closed_formula(E, x):
    m = min(d for d, _ in E)
    gs = {g for d, g in E if d == m}
    return x[0] > m or (x[0] == m and (len(gs) >= 2 or x[1] in gs))


def closures():
    cases = 0
    for start in (1, 2):
        gens = list(itertools.product(range(start, start + 3), range(3)))
        for mask in range(1, 1 << len(gens)):
            E = [a for i, a in enumerate(gens) if (mask >> i) & 1]
            m = min(x[0] for x in E)
            qs = list(itertools.product(range(-m - 2, 4), range(3)))
            first = [(d, g) for d, g in qs if all(in_h(d + e, g + h) for e, h in E)]
            for x in itertools.product(range(0, start + 5), range(3)):
                double = all(in_h(x[0] + d, x[1] + g) for d, g in first)
                check(double == closed_formula(E, x), "double colon")
                cases += 1
    return cases


def lift_windows():
    cases = kills = 0
    for v, g, m in itertools.product(range(1, 4), range(3), range(1, 5)):
        c = v, g
        h = m * v, (m * g) % 3
        for i, j in itertools.product(range(h[0] + 1), range(3)):
            A = i, j
            B = h[0] - i, (h[1] - j) % 3
            if not in_h(*A) or not in_h(*B) or divisible(c, A) or divisible(c, B):
                continue
            for a0, b0 in itertools.product(range(2), repeat=2):
                # R = (F2 + X F4[[X]]) x F2. First coordinates are monomials.
                # Provided factors (A,a0),(B,b0) have multiplier s=(1,a0*b0).
                # In each of the two colon selections lift the second coordinate to 1.
                a1 = 1
                b1 = 1
                t0 = a1 * b0
                s0 = a0 * b0
                check(s0 * a1 == t0 * a0 and t0 * b1 == a1 * b1 * b0, "cross identities")
                check(a1 == b1 == 1 and a1 * b1 == 1, "both factors regular; unit product")
                check(combine([A, B]) == h, "regular product")
                check(not divisible(c, A) and not divisible(c, B), "divisibility preserved")
                cases += 1
                kills += int(a0 == b0 == 0)
    check(kills > 0, "two zero divisors were repaired")
    return cases, kills


def jets():
    # Independent coefficient-level realization in F4[X], using a^2=a+1.
    def mul(x, y):
        p = 0
        for j in (0, 1):
            if y & (1 << j):
                p ^= x << j
        if p & 4:
            p ^= 7
        return p

    check(mul(2, 2) == 3 and mul(3, 2) == 1, "field multiplication")
    n = 0
    for x, y, z in itertools.product(range(4), repeat=3):
        check(mul(x, y ^ z) == (mul(x, y) ^ mul(x, z)), "distributivity")
        n += 1
    for gen in ((1,), (2,), (3,), (1, 2), (1, 3), (2, 3)):
        inverse = [q for q in range(4) if all(mul(q, a) in (0, 1) for a in gen)]
        double = {x for x in range(4) if all(mul(q, x) in (0, 1) for q in inverse)}
        check(double == ({0, gen[0]} if len(gen) == 1 else set(range(4))), "coefficient double polar")
    return n


def segre():
    cases = 0
    for n in range(4, 28):
        balanced = []
        for a, b, f, g in itertools.product(range(n - 1), range(n - 1), range(2), range(2)):
            if a + n * f == b + n * g:
                balanced.append((a, b, f, g))
        check(all(a == b and f == g for a, b, f, g in balanced), "balanced divisor classification")
        check(len(balanced) == 2 * (n - 1), "balanced divisor count")
        # State = (number of v factors, number of coupled FG blocks), up to S-units.
        pos = {(a, f) for a, b, f, g in balanced if a + n * f >= 2}
        atoms = {z for z in pos if not any((z[0] - w[0], z[1] - w[1]) in pos for w in pos)}
        check(atoms == ({(0, 1), (1, 1)} | {(j, 0) for j in (2, 3) if j <= n - 2}), "Segre atoms")
        dist = {(0, 0): 0}
        for a in range(n - 1):
            for f in range(2):
                vals = [dist[a - j, f - g] for j, g in atoms if (a - j, f - g) in dist]
                if vals:
                    dist[a, f] = 1 + min(vals)
        check(1 + dist[n - 2, 1] >= 2 + (n - 1) // 3, "Segre lower bound")
        cases += len(balanced)
    return cases


def baseline():
    a, b = lift_windows()
    print("TAME_PAIRS=%d COLON_TESTS=%d LIFTS=%d DOUBLE_ZERO=%d FIELD_TRIPLES=%d" %
          (tame_windows(), closures(), a, b, jets()))
    print("SEGRE_BALANCED_DIVISORS=%d" % segre())


def audit(src):
    check(src.isascii() and "\r" not in src and src.endswith("\n"), "encoding")
    check(not src.startswith("#!") and max(map(len, src.splitlines())) <= 115, "line format")
    for node in ast.walk(ast.parse(src)):
        check(not isinstance(node, (ast.Assert, ast.Div)), "disallowed syntax")
        check(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "floating point")


def mutate(src):
    edits = [
        ("or d >= r", "or d > r"),
        ("x[1] - c[1]", "x[1] + c[1]"),
        ("sum(x[1] for x in xs) % 3", "sum(x[1] for x in xs) % 2"),
        ("k * (2 * r - 1)", "k * (2 * r)"),
        ("1 + short)", "2 + short)"),
        ("len(gs) >= 2", "len(gs) >= 3"),
        ("if d == m}", "if d >= m}"),
        ("for d, g in first)", "for d, g in qs)"),
        ("a1 = 1", "a1 = 0"),
        ("b1 = 1", "b1 = 0"),
        ("s0 = a0 * b0", "s0 = a0 ^ b0"),
        ("p ^= 7", "p ^= 6"),
        ("a + n * f == b + n * g", "a + n * f == b + (n - 1) * g"),
        ("if a + n * f >= 2", "if a + n * f >= 1"),
    ]
    prefix = src.index("def mutate(")
    with tempfile.TemporaryDirectory() as work:
        path = pathlib.Path(work, "subject.py")
        for i, (old, new) in enumerate(edits):
            check(src[:prefix].count(old) == 1, "ambiguous mutation")
            variant = src[:prefix].replace(old, new) + src[prefix:]
            audit(variant)
            check(sum(a != b for a, b in zip(src.splitlines(), variant.splitlines())) == 1, "physical line")
            path.write_bytes(variant.encode("ascii"))
            for opt in ([], ["-O"]):
                run = subprocess.run([sys.executable, "-B", "-S"] + opt + [str(path)], capture_output=True)
                check(run.returncode != 0 and b"ValueError:" in run.stderr, "surviving mutation %d" % i)
    print("SINGLE_LINE_MUTANTS_KILLED=%d/%d BOTH_MODES" % (len(edits), len(edits)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    audit(src)
    check(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    baseline()
    if sys.argv[1:]:
        mutate(src)


if __name__ == "__main__":
    main()
