"""Exact finite checks for labelled magnetic branches on a disk.

The spectral identity is an analytic theorem, not a conclusion of this program.
No network, dependencies, or external test data are used.
"""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb

import argparse
import ast
import os
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys
import tempfile


def require(ok, name):
    if not ok:
        raise ValueError("check:" + name)


def plus(a, b):
    c = dict(a)
    for k, value in b.items():
        c[k] = c.get(k, 0) + value
    return {k: v for k, v in c.items() if v}


def scale(c, a):
    return {k: c * v for k, v in a.items() if c * v}


def times(a, b):
    c = {}
    for j, v in a.items():
        for k, w in b.items():
            c[j + k] = c.get(j + k, 0) + v * w
    return {k: v for k, v in c.items() if v}


def euler(a):
    return {k: k * v for k, v in a.items() if k * v}


def evaluate(a, r):
    return sum((v * r ** k for k, v in a.items()), Q(0))


def riccati(t, sign, count):
    # a(r)=t*r^2*(1-r^2), D=r*d/dr; Dm=(sign*N+a)^2-m^2.
    field = {2: t, 4: -t}
    terms = [scale(sign, field)]
    for k in range(count):
        y = scale(-1, euler(terms[k]))
        if k == 0:
            y = plus(y, times(field, field))
        for h in range(k + 1):
            y = plus(y, scale(-1, times(terms[h], terms[k - h])))
        terms.append(scale(Q(1, 2), y))
    return terms


def diff_value(a, r):
    # Independently evaluate the radial derivative, avoiding polynomial helpers.
    return sum((v * j * r ** (j - 1) for j, v in a.items() if j), Q(0))


def centered(beta, a, h):
    # x=a*(n+h); h is the signed fractional offset, not the dimensional shift.
    return tuple(sum(beta[m - 1] * a ** m * comb(d - 1, m - 1) * (a * h) ** (d - m)
                     for m in range(1, d + 1)) for d in range(1, len(beta) + 1))


def indexed(jet, a, h):
    return tuple(sum(jet[m - 1] * Q(1, a ** m) * comb(d - 1, m - 1) * (-h) ** (d - m)
                     for m in range(1, d + 1)) for d in range(1, len(jet) + 1))


def polytrim(a):
    while a and not a[-1]:
        a.pop()
    return a


def divrem(u, v):
    u = polytrim(list(u))
    q = [0] * max(0, len(u) - len(v) + 1)
    require(v[-1] == 1, "monic")
    while len(u) >= len(v):
        i = len(u) - len(v)
        c = u[-1]
        q[i] = c
        for j, d in enumerate(v):
            u[i + j] -= c * d
        polytrim(u)
    return q, u


@lru_cache(None)
def cyclo(k):
    f = [-1] + [0] * (k - 1) + [1]
    for d in range(1, k):
        if k % d == 0:
            f, rem = divrem(f, cyclo(d))
            require(not rem, "cyclotomic factor")
    return f


def root_vector(weights, step):
    f = [0] * step
    for i, c in enumerate(weights):
        f[i % step] += c
    return tuple(divrem(f, cyclo(step))[1])


def multiplicities(weights, step, shift):
    n = len(weights)
    goal = root_vector(weights, step)
    choices = set()
    for plus_count, minus_count in product((0, 1), repeat=2):
        trial = [0] * step
        trial[shift] += (n // step) * plus_count
        trial[(-shift) % step] += (n // step) * minus_count
        if root_vector(trial, step) == goal:
            if (2 * shift) % step == 0:
                choices.add((plus_count + minus_count,))
            else:
                choices.add((plus_count, minus_count))
    require(len(choices) == 1, "unique Fourier census")
    return choices.pop()


def algebra():
    # Integer ticks with a common period; no irrationality tests are inferred.
    # The two endpoints at a given step specify positive and negative grid marks.
    schemes = [(4, 0), (6, 1), (8, 4), (12, 4), (24, 4), (40, 8), (60, 10)]
    period = 120
    palette = [(2, 3, 4, 1), (2, 3, 4, -1), (0, -2, 1, 3), (2, 3, 4, 2)]
    trials = 0
    for z in range(11):
        grids = {}
        data = [Counter() for _ in range(period)]
        for j, (a, b) in enumerate(schemes):
            cols = (palette[(j * j + z) % 4], palette[((z + 2) * j + 3 * z + 1) % 4])
            grids[a] = cols
            for branch, mark in zip((b, -b), cols):
                for x in range(branch % a, period, a):
                    data[x][mark] += 1
                h = Q(branch, a)
                bb = indexed(mark, a, h)
                require(centered(bb, a, h) == mark, "reindex inverse")
                # Independent expansion: 1/x expressed in the n-coordinate.
                require(bb[0] == Q(mark[0], a), "first coordinate")
                require(bb[1] == Q(mark[1], a * a) - Q(mark[0], a) * h, "second coordinate")
        for a, b in sorted(schemes, reverse=True):
            totals = {c: multiplicities([row[c] for row in data], a, b) for c in palette}
            for c, rec in totals.items():
                exp = tuple(int(c == m) for m in grids[a])
                truth = (sum(exp),) if 2 * b % a == 0 else exp
                require(rec == truth, "label or unordered amount")
                residues = (b,) if len(rec) == 1 else (b, -b)
                for v, residue in zip(rec, residues):
                    for x in range(residue % a, period, a):
                        data[x][c] -= v
                        require(data[x][c] >= 0, "nonnegative subtraction")
                trials += 1
        require(all(not any(d.values()) for d in data), "empty remainder")
    # At a forbidden quarter shift the two nontrivial marks can cancel at the first harmonic.
    quarter = [0, 1, 0, 1]
    require(root_vector(quarter, 4) == (), "quarter degeneracy")
    return trials


def interpolate(samples):
    # Rational Lagrange interpolation in z=1/x of x*(lambda-x).
    result = {}
    for i, (z, value) in enumerate(samples):
        term = {0: value}
        for j, (w, _) in enumerate(samples):
            if j != i:
                term = times(term, {0: -w, 1: 1})
                term = scale(Q(1, z - w), term)
        result = plus(result, term)
    return tuple(result.get(k, 0) for k in range(len(samples)))


def sampled_windows():
    # Integral-tick commensurate example only. Four finite terms, exactly no remainder.
    period = 24
    rows = [(4, 0, (1, 2, 1, -3)), (4, 0, (1, 2, 1, 2)),
            (6, 1, (-1, 5, -2, 1)), (6, -1, (1, 2, 1, -3)),
            (8, 4, (1, 2, 1, 2)), (8, -4, (1, -2, 5, 2)),
            (12, 0, (1, 2, 1, -3)), (12, 0, (1, 2, 1, -3))]
    cases = 0
    for v in range(period):
        active = sorted(mark for a, b, mark in rows if (v - b) % a == 0)
        samples = [[] for _ in active]
        for n in (100, 101, 108, 119):
            center = period * n + v
            combined = []
            for a, b, mark in rows:
                for pos in range(center - 2, center + 3):
                    if (pos - b) % a == 0:
                        y = pos + sum(c * Q(1, pos ** j) for j, c in enumerate(mark, 1))
                        combined.append(y)
            observed = sorted(y for y in combined if abs(y - center) < Q(1, 3))
            require(len(observed) == len(active), "isolated multiplicity")
            for buf, y in zip(samples, observed):
                buf.append((Q(1, center), center * (y - center)))
        require([interpolate(buf) for buf in samples] == active, "whole-jet order")
        cases += sum(len(buf) for buf in samples)
    return cases


def fixtures():
    checks = 0
    for t in (Q(1), Q(-1), Q(1, 6), Q(-4, 7)):
        for s in (-1, 1):
            n = 5
            a = riccati(t, s, n)
            b = riccati(-t, -s, n)
            require(a == b, "conjugation")
            require(evaluate(a[0], 1) == 0, "zero holonomy")
            require(evaluate(a[1], 1) == s * t, "first inverse coefficient")
            require(evaluate(a[2], 1) == -3 * s * t, "second inverse coefficient")
            for r in (Q(1, 3), Q(2, 3), Q(1), Q(5, 4)):
                w = [evaluate(poly, r) for poly in a]
                potential = t * r ** 2 * (1 - r ** 2)
                require(w[0] == s * potential, "order one")
                for k in range(n):
                    rhs = potential ** 2 if k == 0 else 0
                    lhs = r * diff_value(a[k], r) + 2 * w[k + 1]
                    lhs += sum(w[i] * w[k - i] for i in range(k + 1))
                    require(lhs == rhs, "radial Riccati coefficient")
                    checks += 1
    return checks, algebra(), sampled_windows()


def source_checks(p):
    raw = p.read_bytes()
    require(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "ASCII/LF")
    require(not raw.startswith(b"#!") and max(map(len, raw.splitlines())) <= 115, "file form")
    nodes = ast.walk(ast.parse(raw))
    require(not any(isinstance(n, (ast.Assert, ast.Div)) or
                    (isinstance(n, ast.Constant) and isinstance(n.value, float)) for n in nodes), "syntax")


def mode_flags():
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags.extend(["-O"] * sys.flags.optimize)
    return flags


def mode_tag():
    return "%d:%d:%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def mutations():
    # Replace unique executable lines only; the edit descriptions use substrings.
    return [
        ("c[k] = c.get(k, 0) + value", "+ value", "- value"),
        ("return {k: c * v for", "c * v for", "(c + 1) * v for"),
        ("c[j + k] = c.get(j + k", "+ v * w", "- v * w"),
        ("return {k: k * v for", "k * v for", "(k + 1) * v for"),
        ("return sum((v * r ** k", "r ** k", "r ** (k + 1)"),
        ("field = {2: t, 4: -t}", "4: -t", "4: t"),
        ("terms = [scale(sign, field)]", "scale(sign,", "scale(-sign,"),
        ("y = scale(-1, euler", "-1", "1"),
        ("if k == 0:", "== 0", "== 1"),
        ("y = plus(y, times(field, field))", "times(field, field)", "{}"),
        ("for h in range(k + 1):", "k + 1", "k"),
        ("y = plus(y, scale(-1, times", "-1", "1"),
        ("terms.append(scale(Q(1, 2), y))", "Q(1, 2)", "Q(1, 3)"),
        ("return tuple(sum(beta[m - 1]", "(a * h)", "(-a * h)"),
        ("return tuple(sum(jet[m - 1]", "(-h)", "(h)"),
        ("trial[shift] +=", "* plus_count", "* minus_count"),
        ("trial[(-shift) % step] +=", "(-shift)", "(shift)"),
        ("choices.add((plus_count + minus_count,))", "+ minus_count", "- minus_count"),
        ("f[i % step] += c", "+= c", "-= c if i < step else -c"),
        ("data[x][c] -= v", "-= v", "+= v"),
        ("for a, b in sorted(schemes,", "reverse=True", "reverse=False"),
        ("term = times(term, {0: -w", "0: -w", "0: w"),
        ("buf.append((Q(1, center)", "center * (y - center)", "(center + 1) * (y - center)"),
        ("observed = sorted(y for y", "for y in combined", "for y in set(combined)"),
    ]


def run_mutations(path):
    lines = path.read_text(encoding="ascii").splitlines(keepends=True)
    with tempfile.TemporaryDirectory(prefix="steklov_mutate_") as tmp:
        for i, (pref, old, new) in enumerate(mutations()):
            ids = [j for j, x in enumerate(lines) if x.lstrip().startswith(pref)]
            require(len(ids) == 1 and lines[ids[0]].count(old) == 1, "physical edit")
            y = list(lines)
            y[ids[0]] = y[ids[0]].replace(old, new, 1)
            child = Path(tmp).joinpath("case_%02d.py" % i)
            child.write_bytes("".join(y).encode("ascii"))
            env = dict(os.environ, EXPECT_CHILD_MODE=mode_tag(), PYTHONIOENCODING="utf-8")
            r = subprocess.run([sys.executable] + mode_flags() + [str(child), "--child"], env=env,
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            require(r.returncode == 7 and r.stdout.startswith(b"check:") and not r.stderr, "mutation kill")
    return len(mutations())


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--child", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    if args.child:
        if os.environ.get("EXPECT_CHILD_MODE") != mode_tag():
            return 9
        try:
            fixtures()
        except ValueError as exc:
            print(exc)
            return 7
        return 0
    path = Path(__file__)
    source_checks(path)
    checks, counts, values = fixtures()
    print("Exact disk boundary profile: zero normalized flux; b2(+) = t, b2(-) = -t")
    print("Riccati coefficient equalities:", checks)
    print("Exact marked-lattice inversions:", counts)
    print("Unlabelled window entries checked:", values)
    if args.mutate:
        print("Physical algebraic mutations killed:", run_mutations(path))
    return 0


if __name__ == "__main__":
    sys.exit(main())
