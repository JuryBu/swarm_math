"""Finite exact models for the regular ambient ring and its one-dimensional prime quotient."""
import ast
import hashlib
import itertools
import math
from pathlib import Path
import subprocess
import sys
import tempfile


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(flag, name):
    if not flag:
        print("REJECT " + name)
        raise SystemExit(17)


def vectors(n, d):
    if n == 1:
        yield (d,)
    else:
        for a in range(d + 1):
            for tail in vectors(n - 1, d - a):
                yield (a,) + tail


def normal(m):
    a = m[0]  # MUT: a = m[0] + 1
    bit = []
    coeff = []
    for h in m[1:]:
        carry = h // 2  # MUT: carry = h // 3
        a += 2 * carry  # MUT: a += carry
        bit.append(h % 2)  # MUT: bit.append(h % 3)
        coeff.append(carry)  # MUT: coeff.append(2 * carry)
    return a, tuple(bit), tuple(coeff)


def rewrite(m, reverse):
    r = len(m) - 1
    a = m[0]  # MUT: a = 2 * m[0]
    b = list(m[1:])
    u = [0] * r  # MUT: u = [1] * r
    for j in (reversed(range(r)) if reverse else range(r)):
        while b[j] >= 2:
            b[j] -= 2  # MUT: b[j] -= 3
            a += 2  # MUT: a += 3
            u[j] += 1  # MUT: u[j] += 2
    return a, tuple(b), tuple(u)


def series(r, d):
    h = 0  # MUT: h = 1
    for i in range(min(r, d) + 1):
        h += math.comb(r, i)  # MUT: h += 2 * math.comb(r, i)
    return h


def koszul_coefficient(r, d):
    h = 0  # MUT: h = -1
    for j in range(min(r, d // 2) + 1):
        deg = d - 2 * j  # MUT: deg = d - j
        ambient = math.comb(deg + r, r)  # MUT: ambient = math.comb(deg + r + 1, r)
        count = math.comb(r, j)  # MUT: count = math.comb(r + 1, j)
        sign = (-1) ** j  # MUT: sign = 1
        h += sign * count * ambient
    return h


def generic_exponents(g, eps):
    return tuple(2 * v + b for v, b in zip(g, eps))  # MUT: return tuple(v + b for v, b in zip(g, eps))


def invert_generic(image):
    g = tuple(v // 2 for v in image)  # MUT: g = tuple(v // 3 for v in image)
    eps = tuple(v & 1 for v in image)  # MUT: eps = tuple(v & 2 for v in image)
    return g, eps


def hilbert_pole(r):
    # Cancel exact powers of 1-t in the Koszul numerator.
    poly = [0] * (2 * r + 1)
    for j in range(r + 1):
        poly[2 * j] = (-1) ** j * math.comb(r, j)
    order = r + 1  # MUT: order = r + 2
    while sum(poly) == 0 and len(poly) > 1:
        quotient = list(itertools.accumulate(poly[:-1]))
        check(-quotient[-1] == poly[-1], "division by one minus t")
        poly = quotient
        order -= 1  # MUT: order -= 2
    check(poly == [math.comb(r, j) for j in range(r + 1)], "reduced Hilbert numerator")
    check(sum(poly) == 2 ** r, "tangent multiplicity")
    return order


def local_model(r, dmax):
    hs = []
    checked = 0
    for d in range(dmax + 1):
        classes = set()
        monomials = list(vectors(r + 1, d))
        check(len(monomials) == math.comb(r + d, d), "ambient basis")
        for m in monomials:
            a, b, u = z = normal(m)
            check(z == rewrite(m, False) == rewrite(m, True), "symbolic confluence")
            check(all(0 <= h < 2 for h in b), "normal basis")
            check(a + sum(b) == d, "homogeneous relations")
            check(tuple(2 * uj + bj for uj, bj in zip(u, b)) == m[1:], "coefficient exponents")
            classes.add((a, b))  # MUT: classes.add((a, tuple(sorted(b))))
            checked += 1
        hs.append(len(classes))
        check(hs[-1] == series(r, d) == koszul_coefficient(r, d), "Hilbert coefficient")
    expected_rank = 2 ** r  # MUT: expected_rank = 3 ** r
    edim = hs[1]  # MUT: edim = hs[0]
    pole_order = hilbert_pole(r)
    check(hs[-1] == hs[-2] == expected_rank and hs[-1] > 0, "constant end and rank")
    check(edim == r + 1 and edim - pole_order == r, "embedding codimension")
    deficit = math.comb(r + 2, 2) - hs[2]  # MUT: deficit = math.comb(r + 3, 2) - hs[2]
    check(deficit == r, "independent quadratic generators")
    bits = list(itertools.product(range(2), repeat=r))
    check(len(bits) == expected_rank, "fiber length")
    for i in range(r + 1):
        layer = sum(1 for b in bits if sum(b) == i)  # MUT: layer = sum(1 for b in bits if sum(b) < i)
        check(layer == math.comb(r, i), "closed fiber Hilbert function")
    for b in bits:
        for k in range(3):
            g = tuple((j + k) % 3 for j in range(r))
            check(invert_generic(generic_exponents(g, b)) == (g, b), "generic parity basis")
    return checked


def roots_product(roots):
    # Coefficients in F_2[v]; polynomials in x have lists of such coefficients.
    coeff = [1]  # MUT: coeff = [0]
    for n in roots:
        nxt = [0] * (len(coeff) + 1)
        for j, a in enumerate(coeff):
            nxt[j] ^= a << n  # MUT: nxt[j] ^= a << (n + 1)
            nxt[j + 1] ^= a  # MUT: nxt[j + 1] ^= a << 1
        coeff = nxt
    return coeff


def at_power(coeff, n):
    val = 0  # MUT: val = 1
    for a in reversed(coeff):
        val = (val << n) ^ a  # MUT: val = (val << n) | a
    return val


def units_and_charts():
    ns = (1, 2, 4, 7, 11)
    for i in ns:
        root = roots_product([i])
        check(root == [1 << i, 1], "uniformizer")
        for j in ns:
            val = at_power(root, j)
            check(val == (1 << i) ^ (1 << j), "pairwise difference")
            check((val == 0) == (i == j), "comaximality")
    mult = (1, 2, 2, 4, 4, 4)
    coeff = roots_product(mult)
    check(len(coeff) == len(mult) + 1 and coeff[-1] == 1, "monic product")
    for n in ns:
        row = list(coeff)
        order = 0  # MUT: order = 1
        while len(row) > 1 and at_power(row, n) == 0:
            # Synthetic division by x+v^n, highest coefficient first.
            quot = [row[-1]]  # MUT: quot = [row[-1] << 1]
            for h in reversed(row[1:-1]):
                quot.append((quot[-1] << n) ^ h)  # MUT: quot.append((quot[-1] << (n + 1)) ^ h)
            check((quot[-1] << n) == row[0], "exact synthetic division")
            row = list(reversed(quot))
            order += 1  # MUT: order += 2
        check(order == mult.count(n), "finite valuation divisor")
    return len(ns) ** 2


def square_shift():
    # Sparse characteristic-two polynomials in (b, y, pi, u), coefficient one.
    b = (1, 0, 0, 0)  # MUT: b = (0, 1, 0, 0)
    y = (0, 1, 0, 0)  # MUT: y = (0, 0, 1, 0)
    p = (0, 0, 1, 0)  # MUT: p = (0, 0, 0, 1)
    u = (0, 0, 0, 1)  # MUT: u = (1, 0, 0, 0)
    square = set()
    for m in [b, y]:
        for n in [b, y]:
            term = tuple(i + j for i, j in zip(m, n))  # MUT: term = tuple(i * j for i, j in zip(m, n))
            square.symmetric_difference_update({term})  # MUT: square.update({term})
    check(square == {(2, 0, 0, 0), (0, 2, 0, 0)}, "Frobenius translation")
    val = tuple(2 * i + j for i, j in zip(p, u))  # MUT: val = tuple(i + 2 * j for i, j in zip(p, u))
    result = square.symmetric_difference({(2, 0, 0, 0), val})  # MUT: result = square.union({(2, 0, 0, 0), val})
    check(result == {(0, 2, 0, 0), (0, 0, 2, 1)}, "translated equation")
    check(min(sum(m[:3]) for m in result) == 2, "order two")


def main():
    n = sum(local_model(r, r + 1) for r in range(1, 7))
    pairs = units_and_charts()
    square_shift()
    print("r=1..6; homogeneous raw monomials=%d; uniformizer pairs=%d; exact models OK" % (n, pairs))


def mutations():
    lines = Path(__file__).read_text(encoding="ascii").splitlines()
    marker = "  # " + "MUT: "
    sites = [(i, ln.split(marker)) for i, ln in enumerate(lines) if marker in ln]
    check(len(sites) >= 40, "physical site count")
    hashes = set()
    reasons = set()
    with tempfile.TemporaryDirectory() as tmp:
        for i, parts in sites:
            lhs, rhs = parts
            changed = lines[:]
            changed[i] = lhs[:len(lhs) - len(lhs.lstrip())] + rhs
            data = ("\n".join(changed) + "\n").encode("ascii")
            ast.parse(data)
            digest = hashlib.sha256(data).hexdigest()
            check(digest not in hashes, "unique physical source")
            hashes.add(digest)
            p = Path(tmp).joinpath("mutant_%03d.py" % (i + 1))
            p.write_bytes(data)
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            rr = subprocess.run(args + [str(p)], capture_output=True, timeout=30)
            good = rr.returncode == 17 and rr.stderr == b"" and rr.stdout.startswith(b"REJECT ")
            check(good, "mutant line %d; rc=%d" % (i + 1, rr.returncode))
            reasons.add(rr.stdout.strip())
    print("single-site physical source mutants rejected=%d; rejection labels=%d" % (len(hashes), len(reasons)))


if __name__ == "__main__":
    main()
    if sys.argv[1:] == ["--mutations"]:
        mutations()
