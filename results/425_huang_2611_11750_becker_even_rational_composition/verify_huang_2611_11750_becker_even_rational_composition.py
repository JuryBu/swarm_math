from __future__ import annotations

import argparse
import ast
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(flag, name):
    if not flag:
        raise ValueError("certificate:" + name)


def tidy(p):
    return {k: v for k, v in p.items() if v}


def plus(p, q):
    z = dict(p)
    for k, v in q.items():
        z[k] = z.get(k, 0) + v
    return tidy(z)


def neg(p):
    return {k: -v for k, v in p.items()}


def times(p, q):
    z = {}
    for (a, b), c in p.items():
        for (i, j), d in q.items():
            k = (a + i, b + j)
            z[k] = z.get(k, 0) + c * d
    return tidy(z)


def pw(p, n):
    z = {(0, 0): 1}
    for unused in range(n):
        z = times(z, p)
    return z


def deriv(p, axis):
    z = {}
    for k, v in p.items():
        if k[axis]:
            t = list(k)
            t[axis] -= 1
            z[tuple(t)] = v * k[axis]
    return z


def jac(p, q):
    return plus(times(deriv(p, 0), deriv(q, 1)), neg(times(deriv(p, 1), deriv(q, 0))))


one = {(0, 0): 1}
x = {(1, 0): 1}
y = {(0, 1): 1}


def equal(p, q, name):
    check(p == q, name)


def arithmetic():
    equal(deriv({(5, 2): 7}, 0), {(4, 2): 35}, "derivative-weight")
    equal(times(x, y), {(1, 1): 1}, "monomial-product")
    for d in (2, 4, 6, 8):
        f = times(plus(one, pw(x, d)), plus(one, pw(y, d)))
        g = plus(plus(pw(one, d), pw(x, d)), plus(pw(y, d), pw(times(x, y), d)))
        equal(f, g, "four-products")
        mixed = pw(plus(x, y), d).get((d - 2, 2), 0)
        check(mixed == math.comb(d, 2), "mixed-coefficient")
        pole = plus(one, times(x, y))
        den = pw(pole, d)
        for z in (one, x, y, times(x, y)):
            equal(pw(times(pole, z), d), times(den, pw(z, d)), "clearing")
    brahm = plus(pw(plus(one, neg(times(x, y))), 2), pw(plus(x, y), 2))
    equal(brahm, times(plus(one, pw(x, 2)), plus(one, pw(y, 2))), "degree-two-countercontrol")
    for r, s, n in ((2, 2, 3), (2, 3, 4), (3, 3, 5)):
        target = r * s
        check(n < target < 16, "quartic-range")
        residues = {pow(i, 4, 16) for i in range(16)}
        check(residues == {0, 1}, "fourth-power-residues")
        sums = {0}
        for unused in range(n):
            sums = {(i + j) % 16 for i in sums for j in residues}
        check(target not in sums and sums == set(range(n + 1)), "residue-exclusion")


def projective():
    count = 0
    top_hits = 0
    for k in range(1, 6):
        for j in range(1, 5):
            a = plus(pw(x, k), plus(y, times(x, pw(y, j))))
            b = plus(times(pw(x, k), y), one)
            c = plus(times(pw(x, k - 1), pw(y, j)), plus(x, y))
            pairs = ((a, b, c), (b, c, a), (c, a, b))
            jj = {}
            for p, q, r in pairs:
                jj = plus(jj, times(p, jac(q, r)))
            for i, w in enumerate((x, y)):
                m = max(t[i] for p in (a, b, c) for t in p)
                bound = 3 * m - 2
                actual = max(t[i] for t in jj)
                check(actual <= bound, "jacobian-degree")
                top_hits += int(actual == bound)
            def diff(p, axis):
                return plus(times(c, deriv(p, axis)), neg(times(p, deriv(c, axis))))
            scaled = plus(times(diff(a, 0), diff(b, 1)), neg(times(diff(a, 1), diff(b, 0))))
            equal(scaled, times(c, jj), "affine-chart-determinant")
            count += 1
    check(top_hits > 0, "sharp-jacobian-upper-bound")
    return count


def pole_cost(d, e, t):
    return d * e + t - int(t == 0)


def local_and_degree():
    germs = 0
    budgets = 0
    for d in range(4, 27, 2):
        for e in range(4):
            for t in (0, 1):
                m = d * e + t
                if not m:
                    continue
                g = times(pw(x, m), plus(one, pw(y, 2)))
                v = y if t == 0 else plus(one, times(x, y))
                dxdy = jac(g, v)
                check(min(i for i, j in dxdy) == pole_cost(d, e, t), "exact-local-order")
                check(pole_cost(d, e, t) >= (d - 1) * e + t, "pole-divisor")
                germs += 1
        for a in range(49):
            lo = (d - 1) * a + d
            hi = 3 * a + 1
            gap = (d - 4) * a + d - 1
            check(lo - hi == gap and gap >= 3, "degree-contradiction")
            budgets += 1
    return germs, budgets


def genus(d, residues):
    indices = [d // math.gcd(d, v) for v in residues]
    twice = -2 * d + 2 * sum(d - d // e for e in indices)
    return indices, twice


def covers():
    valid = 0
    for d in range(4, 25, 2):
        for k in range(1, 5):
            for v in itertools.combinations_with_replacement(range(1, d), k):
                if (2 * sum(v)) % d or math.gcd(d, *v) != 1:
                    continue
                indices, twice = genus(d, v)
                check(len(v) >= 2 and max(indices) >= 3, "branch-pairs")
                check(twice >= Fraction(d, 3) and twice % 2 == 0, "genus-positive")
                valid += 1
        ix, g = genus(d, [1, d - 1])
        check(ix == [d, d] and g == 2 * d - 4, "symmetric-full-ramification")
        check(genus(d, [d // 2])[0] == [2], "reducible-one-pair")
        chars = {(i, j): ((i + j) % d) for i in range(d) for j in range(d)}
        check(chars[1, 0] == chars[0, 1] == 1 and chars[0, 0] == 0, "two-deck-characters")
    return valid


def leading_and_roots():
    count = 0
    for d in (2, 4, 6, 8, 10):
        coeff = [Fraction(1)]
        for i in range(1, 10):
            coeff.append(coeff[-1] * (Fraction(1, d) - i + 1) * Fraction(1, i))
        v = [Fraction(1)] + [Fraction(0)] * 9
        for unused in range(d):
            v = [sum(v[j] * coeff[i - j] for j in range(i + 1)) for i in range(10)]
        check(v == [1, 1] + [0] * 8, "formal-root-jet")
        for i, j, k in itertools.product(range(3), repeat=3):
            p = plus({(i, 0): -2}, {(i + 1, 0): 1})
            q = plus({(j, 0): 3}, {(j + 1, 0): -2})
            den = plus({(k, 0): 1}, {(k + 1, 0): 1})
            actual = min(z[0] for z in plus(pw(p, d), pw(q, d))) - d * min(z[0] for z in den)
            check(actual == d * (min(i, j) - k), "signed-leading-coefficients")
            count += 1
    return count


def law():
    arithmetic()
    p = projective()
    l, b = local_and_degree()
    g = covers()
    v = leading_and_roots()
    print("products=4 quartic_signatures=3 quadratic_control=PASS")
    print("projective_frames=%d pole_germs=%d degree_budgets=%d" % (p, l, b))
    print("cyclic_branch_profiles=%d root_jets=5 valued_fractions=%d" % (g, v))
    print("finite_certificates=PASS general_proofs=manuscript")


def gate(src):
    data = src.encode("ascii")
    check(data.splitlines()[0] == b"from __future__ import annotations", "first-line")
    check(b"\r" not in data and data.endswith(b"\n"), "line-ending")
    check(max(map(len, data.splitlines())) <= 115, "width")
    tree = ast.parse(src, feature_version=(3, 9))
    check(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "ast-gate")
    check(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "literal")


def mutants(src):
    # Restrict replacements to the program before this manifest.
    head, tail = src.split("def mutants" + "(src):", 1)
    recipes = (
        ("v * k[axis]", "v * (k[axis] + 1)"),
        ("k = (a + i, b + j)", "k = (a + i, b + j + 1)"),
        ("neg(times(x, y))", "times(x, y)"),
        ("range(n + 1)),", "range(n)),"),
        ("3 * m - 2", "3 * m - 3"),
        ("times(c, jj),", "times(b, jj),"),
        ("int(t == 0)", "int(t == 1)"),
        ("(d - 1) * a + d", "(d - 2) * a + d"),
        ("3 * a + 1", "3 * a + 2"),
        ("(d - 4) * a + d - 1", "(d - 4) * a + d"),
        ("math.gcd(d, v) for v", "math.gcd(d, v + 1) for v"),
        ("-2 * d + 2 * sum", "-2 * d + sum"),
        ("(i + j) % d", "i % d"),
        ("Fraction(1, d) - i + 1", "Fraction(1, d) - i"),
        ("min(i, j) - k", "max(i, j) - k"),
    )
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        for old, new in recipes:
            check(head.count(old) == 1, "edit-not-unique:" + old)
            body = head.replace(old, new, 1) + "def mutants" + "(src):" + tail
            file = Path(td).joinpath("mutant.py")
            file.write_bytes(body.encode("ascii"))
            argv = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                argv.append("-O")
            p = subprocess.run(argv + [str(file)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            check(p.returncode != 0 and b"ValueError: certificate:" in p.stderr, "mutant-survived:" + old)
            killed += 1
    print("physical_mutants=%d killed=%d survivors=0" % (len(recipes), killed))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    src = Path(__file__).read_bytes().decode("ascii")
    gate(src)
    law()
    if args.mutate:
        mutants(src)


if __name__ == "__main__":
    main()
