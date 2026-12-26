"""Exact regression checks. Python 3.9+, standard library, integer arithmetic."""
import argparse
from collections import defaultdict
from math import comb
from pathlib import Path
import subprocess
import os
import sys
import tempfile

if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
if hasattr(sys.stderr, 'reconfigure'):
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')


class CheckError(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise CheckError(label)


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def unit(n, j):
    return tuple(int(i == j) for i in range(n))


def addto(out, key, value):
    out[key] += value


def clean(poly):
    return {k: v for k, v in poly.items() if v}


def mul(a, b, accept):
    out = defaultdict(int)
    for u, x in a.items():
        for v, y in b.items():
            w = plus(u, v)
            if accept(w):
                addto(out, w, x * y)
    return clean(out)


def scale_add(a, b, sign):
    out = defaultdict(int, a)
    for u, x in b.items():
        out[u] += sign * x
    return clean(out)


def power(a, m, zero, accept):
    out = {zero: 1}
    while m:
        if m & 1:
            out = mul(out, a, accept)
        m //= 2
        if m:
            a = mul(a, a, accept)
    return out


def models():
    # Atoms, fixed decompositions of the remaining variables, costs, modulus.
    return [
        (((1, 0, 0), (1, 0, 1)), ((0, 1), (1, 1)), (3, 2), 2),
        (((1, 0, 0), (0, 1, 1), (1, 0, 2)),
         ((0, 1), (1, 1, 2), (0, 2, 2)), (2, 3, 1), 3),
    ]


def symbol(model):
    atoms, words, costs, modulus = model
    na, n = len(atoms), len(atoms) + len(words)
    z = (0,) * n
    gens = list(atoms)
    M = []
    K = defaultdict(int, {z: 1})
    for i in range(n):
        K[unit(n, i)] += 1
    for word, cost in zip(words, costs):
        mono = tuple(word.count(i) for i in range(n))
        g = tuple(sum(atoms[i][j] for i in word) for j in range(3))
        gens.append((g[0], g[1], g[2] % modulus))
        M.append(mono)
        K[mono] -= cost  # symbol-sign
    return z, gens, M, clean(K)


def grade(w, gens, modulus):
    x, y, z = (sum(u * g[j] for u, g in zip(w, gens)) for j in range(3))
    return x, y, z % modulus  # quotient


def height(w, gens):
    return sum((g[0] + g[1]) * k for k, g in zip(w, gens))


def euler(model, m, limit):
    z, gens, M, K = symbol(model)
    atoms, words, costs, modulus = model
    n, na = len(z), len(atoms)
    by_h = [dict() for _ in range(limit + 1)]
    by_h[0][z] = 1
    for d in range(1, limit + 1):
        acc = defaultdict(int)
        for i, g in enumerate(gens):
            b = g[0] + g[1]
            if b > d:
                continue
            factor = (m + 1) * b - d  # euler-factor
            for p, c in by_h[d - b].items():
                acc[plus(p, unit(n, i))] += factor * c
                if i >= na:
                    j = i - na
                    acc[plus(p, M[j])] -= factor * costs[j] * c  # euler-minus
        ck(all(c % d == 0 for c in acc.values()), "euler-division")
        by_h[d] = clean({p: c // d for p, c in acc.items()})
    return {p: c for layer in by_h for p, c in layer.items()}


def check_formal():
    for index, model in enumerate(models()):
        atoms, words, costs, q = model
        z, gens, M, K = symbol(model)
        n = len(z)
        for j, word in enumerate(words):
            g = grade(M[j], gens, q)
            ck(g == gens[len(atoms) + j], "word-class")
        # A true parity carry, and a different nonzero normal class.
        if index == 0:
            ck(grade((0, 2, 0, 0), gens, q) == (2, 0, 0), "torsion-carry")
            ck(grade((1, 1, 0, 0), gens, q) == (2, 0, 1), "torsion-distinct")
        for m in (1, 3, 11, 24000):
            limit = 7
            got = euler(model, m, limit)
            # Independent binomial expansion of (1+increment)^m, truncated.
            inc = {p: c for p, c in K.items() if p != z}
            term = {z: 1}
            ref = dict(term)
            for j in range(1, min(m, limit) + 1):
                term = mul(term, inc, lambda p: height(p, gens) <= limit)
                ref = scale_add(ref, term, comb(m, j))
            ck(got == ref, "euler-vs-convolution")
            if m == 24000:
                ck(all(c > 0 for c in got.values()), "formal-positive")
                # Verify the entire polynomial inequality, including every
                # monomial occurring on its right, not only keys of the left.
                rhs = defaultdict(int)
                for p, c in got.items():
                    for i in range(len(atoms)):
                        v = plus(p, unit(n, i))
                        if height(v, gens) <= limit:
                            rhs[v] += m * c
                for p in set(rhs) | set(got):
                    ck(4 * height(p, gens) * got.get(p, 0) >= rhs[p],
                       "absorption-lower-bound")
    print("formal: Euler versus direct power; two gradings; absorption verified")


def any_key(_):
    return True


def mon(a):
    return {(a,): 1}


def onevar(a):
    return {(k,): v for k, v in enumerate(a) if v}


def prod(a, b):
    return mul(a, b, any_key)


def pow1(a, k):
    return power(a, k, (0,), any_key)


def coset_case():
    # L = Z^2, L_F = 2Z x {0}. Both actual height-one classes occur.
    P = onevar([1, 0, 1])
    A = onevar([1, 0, -1, 0, 1])
    B = onevar([0, 1, 0, 1])
    q21 = {(3,): -2}
    q20 = onevar([1, 0, -1])
    # Independent lift representatives: the product B^2 has carry x^2.
    H = [A, B, scale_add(prod(P, q21), prod(A, B), 3),
         scale_add(prod(P, q20), prod(B, B), 2)]
    lifts = (0, 1, 1, 0)  # lifted-shifts
    ck(all(sum(p.values()) > 0 for p in H), "positive-library")
    lib = []
    for p, t in zip(H, lifts):
        ck(all((k - t) % 2 == 0 for (k,) in p), "library-lattice")
        lib.append({((k - t) // 2,): v for (k,), v in p.items()})
    base = {k: v for k, v in zip(((0,), (1,)), (1, 1))}
    original = {}
    for j, row in ((0, P), (1, scale_add(A, B, 1)),
                   (2, scale_add(q21, q20, 1))):
        for (x,), v in row.items():
            original[x, j] = v
    model = models()[0]
    z, gens, _, _ = symbol(model)
    for m in (3, 8, 17):
        limit = min(m, 6)
        ref = power(original, m, (0, 0), lambda p: p[1] <= limit)
        rec = defaultdict(int)
        for mono, c in euler(model, m, limit).items():
            d = height(mono, gens)
            fac = pow1(base, m - d)  # residual-face
            shift = sum(a * b for a, b in zip(mono, lifts))
            for t, k in zip(lib, mono):
                fac = prod(fac, pow1(t, k))
            for (i,), x in fac.items():
                rec[2 * i + shift, d] += c * x  # restore-lattice
        ck(clean(rec) == ref, "graded-specialization")
    print("specialization: nonsplit face lattice, Laurent shifts, exact slice identity")


def rectangle(eps):
    J = (0, 1, 2, 3, 5)
    B = {(i, j) for i in range(3) for j in J}
    poly = {b: (1, 2, 1)[b[0]] for b in B}
    poly[1, 1] = eps - 2  # signed-row
    return B, clean(poly)


def check_rectangle():
    B, poly = rectangle(1)
    weights = poly
    actual = B
    minima = []
    for m in range(1, 7):
        ck((0, 5 * m - 1) not in actual and (m, m) in actual, "real-hole")
        minima.append(min(weights.get(k, 0) for k in actual))
        if m == 2:
            ck(weights.get((2, 1), 0) == 0, "sharp-predecessor")
        if m >= 3:
            ck(all(weights.get(k, 0) > 0 for k in actual), "positive-block")
        weights = prod(weights, poly)
        actual = {plus(a, b) for a in actual for b in B}
    ck(minima[:2] == [-1, 0], "early-minima")
    for m in (1, 2, 4, 9):
        _, old = rectangle(0)
        row = power(old, m, (0, 0), lambda p: p[1] <= 1)
        real = {i: v for (i, j), v in row.items() if j == 1}
        def bino(n, j):
            return comb(n, j) if 0 <= j <= n else 0
        body = 2 * m - 2
        ref = {j: m * (bino(body, j) - 2 * bino(body, j - 1)
                       + bino(body, j - 2)) for j in range(2 * m + 1)}
        ck(real == clean(ref) and sum(real.values()) == 0 and min(real.values()) < 0,
           "atom-wall")
    print("rectangle: exact minima for powers 1..6:", *minima)


def mixed():
    # A finite stress check only; the moving-saddle proof is analytic.
    H = onevar([1, -1, 1])
    for N, k in ((33, 4), (65, 8), (129, 11)):
        # P=(1+x)^2; signed H^k. Cross-check with H=(1+x^3)/(1+x).
        f = prod(pow1(onevar([1, 2, 1]), N), pow1(H, k))
        lo, hi = (2 * N + 2 * k) // 3, (4 * N + 4 * k) // 3
        for j in range(lo, hi + 1):
            ref = sum(comb(k, i) * comb(2 * N - k, j - 3 * i)
                      for i in range(k + 1) if 0 <= j - 3 * i <= 2 * N - k)
            ck(f.get((j,), 0) == ref and ref > 0, "mixed-binomial")
    print("mixed: exact binomial control of signed growing factors")


# MUTATION_TABLE
MUTANTS = [
    ("symbol-sign", "K[mono] -= cost", "K[mono] += cost", "euler-vs-convolution"),
    ("torsion", "return x, y, z % modulus", "return x, y, z", "word-class"),
    ("euler-time", "(m + 1) * b - d", "m * b - d", "euler-vs-convolution"),
    ("euler-height", "(m + 1) * b - d", "(m + 1) - d", "euler-division|euler-vs-convolution"),
    ("euler-sign", "acc[plus(p, M[j])] -=", "acc[plus(p, M[j])] +=", "euler-vs-convolution"),
    ("lift-parity", "lifts = (0, 1, 1, 0)", "lifts = (0, 0, 1, 0)", "library-lattice"),
    ("carry", "prod(P, q20), prod(B, B)", "prod(P, q20), prod(A, A)", "graded-specialization"),
    ("atom-word", "prod(P, q21), prod(A, B)", "prod(P, q21), prod(B, B)", "library-lattice"),
    ("residual", "pow1(base, m - d)", "pow1(base, m)", "graded-specialization"),
    ("restore", "rec[2 * i + shift, d]", "rec[2 * i, d]", "graded-specialization"),
    ("threshold", "poly[1, 1] = eps - 2", "poly[1, 1] = eps - 1", "sharp-predecessor"),
    ("zero-row", "body = 2 * m - 2", "body = 2 * m", "atom-wall"),
    ("mixed-index", "j - 3 * i", "j - 2 * i", "mixed-binomial"),
]


def suite():
    check_formal()
    coset_case()
    check_rectangle()
    mixed()


def mutations():
    src = Path(__file__).read_bytes()
    ck(b'\r' not in src and src.endswith(b'\n'), "source-lf")
    head, tail = src.decode("utf-8").split("\n# MUTATION_TABLE\n", 1)
    with tempfile.TemporaryDirectory() as td:
        for name, old, new, allowed in MUTANTS:
            ck(old in head, "missing-mutation-" + name)
            code = head.replace(old, new) + "\n# MUTATION_TABLE\n" + tail
            compile(code, name + ".py", "exec")
            path = Path(os.path.join(td, name + ".py"))
            path.write_bytes(code.encode("utf-8"))
            argv = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                argv.append("-O")
            result = subprocess.run(argv + [str(path)], stdout=subprocess.PIPE,
                                    stderr=subprocess.PIPE, timeout=60)
            err = result.stderr.decode("utf-8").strip()
            ck(result.returncode == 3 and err in {"FAIL " + x for x in allowed.split("|")},
               "mutant-" + name + ": " + err)
            print("killed", name, err)
    print("mutations:", len(MUTANTS), "/", len(MUTANTS))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    try:
        suite()
        if args.mutate:
            mutations()
    except CheckError as exc:
        print("FAIL", exc, file=sys.stderr)
        sys.exit(3)
