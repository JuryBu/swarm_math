import itertools
import math
import subprocess
import sys
import tempfile
from pathlib import Path


class Reject(Exception):
    pass


def need(ok, why):
    if not ok:
        raise Reject(why)


def add(a, b, q):
    if q == 4:
        return a ^ b
    return (a + b) % q


def mul(a, b, q):
    if q != 4:
        return (a * b) % q
    raw = (a if b & 1 else 0) ^ ((a << 1) if b & 2 else 0)
    return raw ^ (7 if raw & 4 else 0)


def fpow(x, exp, q):
    y = 1
    for _ in range(exp):
        y = mul(y, x, q)
    return y


def padd(a, b, p):
    return {i: t for i in set(a) | set(b) if (t := (a.get(i, 0) + b.get(i, 0)) % p)}


def pmul(a, b, p):
    d = {}
    for i, x in a.items():
        for j, y in b.items():
            d = padd(d, {i + j: x * y}, p)
    return d


def ppow(a, k, p):
    r = {0: 1}
    for _ in range(k):
        r = pmul(a, r, p)
    return r


def obstruction(j, delta, q, p):
    dq = ppow(delta, q, p)  # M01
    u = padd(j, {i: -x for i, x in delta.items()}, p)  # M02
    v = padd(j, dq, p)  # M03
    left = pmul(ppow(j, q - 1, p), ppow(u, q + 1, p), p)  # M04
    return padd(left, {i: -x for i, x in ppow(v, q + 1, p).items()}, p)  # M05


def pair_coeff(theta, g, a, b, q, size):
    left = (add(mul(a, g, size), mul(b, fpow(theta, q, size), size), size),
            add(a, mul(b, fpow(g, q, size), size), size), b)  # M06
    right = (add(mul(theta, b, size), mul(g, fpow(a, q, size), size), size),
             add(mul(g, fpow(b, q, size), size), fpow(a, q * q, size), size),
             fpow(b, q * q, size))  # M07
    return left, right


def ore(u, v, q, size):
    out = [0] * (len(u) + len(v) - 1)
    for i, a in enumerate(u):
        for j, b in enumerate(v):
            out[i + j] = add(out[i + j], mul(a, fpow(b, pow(q, i), size), size), size)
    return out


def ore_poly(u, v, q, p):
    out = [{} for _ in range(len(u) + len(v) - 1)]
    for i, a in enumerate(u):
        for j, b in enumerate(v):
            term = pmul(a, {k * pow(q, i): x for k, x in b.items()}, p)
            out[i + j] = padd(out[i + j], term, p)
    return out


def symbolic():
    for q, p in ((2, 2), (3, 3), (4, 2), (5, 5)):
        gap = 32
        lhs = obstruction({gap: 1}, {1: 1}, q, p)
        rhs = {}
        for h in range(q + 2):
            a = math.comb(q + 1, h)
            u = gap * (2 * q - h) + h
            v = gap * (q + 1 - h) + q * h
            rhs[u] = (rhs.get(u, 0) + a * pow(-1, h)) % p
            rhs[v] = (rhs.get(v, 0) - a) % p
        need(lhs == {i: x for i, x in rhs.items() if x}, "K_bivariate")
        pure = obstruction({1: 1}, {0: 2}, q, p)
        need(max(pure) == 2 * q and pure[2 * q] == 1, "K_monic_2q")


def kow_test():
    count = 0
    for t, g, a, b in itertools.product(range(4), repeat=4):
        left, right = pair_coeff(t, g, a, b, 2, 4)
        v = [t, g, 1]
        u = [a, b]
        need(tuple(ore(u, v, 2, 4)[1:]) == left, "K_left_ore")
        need(tuple(ore(v, u, 2, 4)[1:]) == right, "K_right_ore")
        if left == right and b and g:
            j = fpow(g, 3, 4)
            d = add(fpow(t, 2, 4), t, 4)
            first = mul(j, fpow(add(j, d, 4), 3, 4), 4)
            second = fpow(add(j, fpow(d, 2, 4), 4), 3, 4)
            need(first == second, "K_cm_eq")
            count += 1
    need(count == 24, "K_24_specs")
    return count


def monomial_test():
    count = 0
    for q in (2, 3):
        for s in (1, 2, 3):
            v = [{1: 1}] + [{} for _ in range(s - 1)] + [{0: 1}]
            v2 = ore_poly(v, v, q, q)
            need(ore_poly(v, v2, q, q) == ore_poly(v2, v, q, q), "K_commutant")
            for i in range(1, 2 * s + 2):
                u = [{} for _ in range(i)] + [{0: 1}]
                l, r = ore_poly(u, v, q, q), ore_poly(v, u, q, q)
                need(l[i] != r[i] and l[i] == {pow(q, i): 1} and r[i] == {1: 1}, "K_formal_theta")
                count += 1
    return count


MUT = (
    ("delta, q, p", "delta, 1, p"),
    ("-x", "x"),
    ("padd(j, dq, p)", "padd(j, {i: -x for i, x in dq.items()}, p)"),
    ("q - 1", "q"),
    ("-x", "x"),
    ("add(a, mul(b,", "add(b, mul(b,"),
    ("q * q", "q"),
)


def mutant_runs():
    rows = Path(__file__).read_bytes().decode("ascii").splitlines()
    with tempfile.TemporaryDirectory() as dd:
        dest = Path(dd).joinpath("variant.py")
        for i, (old, new) in enumerate(MUT, 1):
            tag = "# M" + str(i).zfill(2)
            hits = [j for j, row in enumerate(rows) if row.endswith(tag)]
            need(len(hits) == 1 and rows[hits[0]].count(old) == 1, "anchor_" + tag)
            copy = rows[:]
            copy[hits[0]] = copy[hits[0]].replace(old, new)
            dest.write_bytes((chr(10).join(copy) + chr(10)).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(dest), "--mutant"]
            r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
            need(r.returncode == 19 and r.stdout.startswith(b"REJECT ") and not r.stderr, "survived_" + tag)
    return len(MUT)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--mutant" in sys.argv:
        try:
            symbolic()
            kow_test()
        except Reject as reason:
            print("REJECT", reason)
            return 19
        return 0
    symbolic()
    specs = kow_test()
    mono = monomial_test()
    killed = mutant_runs()
    print("KOWALSKI 2612.38613v1: monomial Q6.5 & degree-2q monic CM obstruction verified", specs, mono)
    print("Physical mathematical mutants rejected:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
