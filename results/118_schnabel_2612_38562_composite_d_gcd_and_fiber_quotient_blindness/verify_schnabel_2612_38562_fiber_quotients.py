"""Independent integer verification for composite d-GCD obstructions and divisor-fiber quotients."""
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction

BASE = (9, 30, 231, 78, 105, 429)


def test(ok, tag):
    if not ok:
        raise ValueError("AUDIT:" + tag)


def ceiling(a, b):
    q, r = divmod(a, b)
    return q + int(r != 0)  # C01


def bag(k):
    return [k] * (k - 1) + [k * m for m in BASE]  # C02


def pref(s):
    return [pow(2, j) for j in range(1, s)] + [pow(2, s - 1) * m for m in BASE]  # C03


def density(v):
    return sum((Fraction(1, m) for m in v), Fraction())  # C04


def edges(v, d):
    return {(a, b) for a, b in itertools.combinations(v, 2) if math.gcd(a, b) == d}  # C05


def active(v, d):
    return [m for m in v if m % d == 0]  # C06


def pal(m, d, k, s):
    if not s:
        if m == k:
            return set(range(ceiling(d * (k - 1), k)))  # C07
        if d == k:
            return {k - 1}  # C08
    elif d in [pow(2, i) for i in range(1, s)]:
        return {int(m != d)}  # C09
    if d >= 6 and m in [k * n for n in BASE]:
        return {BASE.index(divmod(m, k)[0])}  # C10
    return {0}


def cert(v, k, s):
    c = Counter(v)
    ds = set()
    for m in c:
        for i in range(1, math.isqrt(m) + 1):
            if m % i == 0:
                ds.update((i, divmod(m, i)[0]))
    for d in sorted(ds - {1}):
        u = active(c, d)
        col = {m: pal(m, d, k, s) for m in u}
        for m in u:
            test(len(col[m]) == ceiling(d * c[m], m) and min(col[m]) >= 0 and max(col[m]) < d, "weights")
        for a, b in edges(u, d):
            test(col[a].isdisjoint(col[b]), "edges")


def harmonic(v):
    def fill(a):
        i = len(a)
        if i == len(v):
            return True
        return any(
            fill(a + [n])
            for n in range(1 if i == 0 else v[i])
            if all((n - j) % math.gcd(v[i], m) != 0 for j, m in zip(a, v))  # C11
        )
    return fill([])


def graph_tests():
    test(ceiling(3, 3) == 1 and ceiling(2, 3) == 1, "ceilings")
    test(bag(6)[:5] == [6] * 5 and len(bag(6)) == 11, "multiplicity")
    test(pref(2) == [2, 18, 60, 462, 156, 210, 858], "first-prefix")
    test(density(BASE) == Fraction(601, 3465), "density")
    test(active((2, 6, 7), 2) == [2, 6], "divisibility")
    hub = BASE[0]
    rim = BASE[1:]
    cyc = {frozenset((rim[i], rim[(i + 1) % 5])) for i in range(5)}
    want = cyc | {frozenset((hub, e)) for e in rim}
    test({frozenset(e) for e in edges(BASE, 3)} == want, "wheel")
    for k in (2, 3, 4, 6, 10, 12, 35):
        v = bag(k)
        test(density(v) == Fraction(k - 1, k) + density(BASE) * Fraction(1, k), "bag-density")
        cert(v, k, 0)
    for s in range(2, 8):
        k = pow(2, s - 1)
        v = pref(s)
        test(len(set(v)) == len(v), "distinct-prefix")
        test(density(v) == Fraction(k - 1, k) + density(BASE) * Fraction(1, k), "prefix-density")
        cert(v, k, s)
    test(harmonic([2, 2]) and not harmonic([2, 2, 2]), "harmonic-base")
    for k in (2, 3, 4, 6):
        for w in ([2, 2], [2, 3], [2, 4, 4], [3, 3, 3, 3], [2, 2, 2]):
            test(harmonic(w) == harmonic([k] * (k - 1) + [k * m for m in w]), "fibre")
    for n in (3, 4):
        okay = any(
            all(p[BASE.index(a)] != p[BASE.index(b)] for a, b in edges(BASE, 3))  # C12
            for p in itertools.product(range(n), repeat=6)
        )
        test(okay == (n == 4), "chromatic")


def mutants():
    return [
        ("C01", "r != 0", "r == 0"),
        ("C02", "[k] * (k - 1)", "[k] * k"),
        ("C03", "range(1, s)", "range(2, s)"),
        ("C04", "Fraction(1, m)", "Fraction(2, m)"),
        ("C05", "== d", "!= d"),
        ("C06", "m % d == 0", "m % d != 0"),
        ("C07", "d * (k - 1)", "d * k"),
        ("C08", "{k - 1}", "{0}"),
        ("C09", "int(m != d)", "0"),
        ("C10", "BASE.index(divmod(m, k)[0])", "1"),
        ("C11", "!= 0", "== 0"),
        ("C12", "!= p[BASE.index(b)]", "== p[BASE.index(b)]"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    graph_tests()
    if sys.argv[1:] == ["check"]:
        return
    src = pathlib.Path(__file__).read_bytes().decode("ascii").splitlines()
    ms = mutants()
    with tempfile.TemporaryDirectory() as tmp:
        for n, (tag, old, new) in enumerate(ms):
            indices = [i for i, line in enumerate(src) if line.endswith("# " + tag)]
            test(len(indices) == 1, "mutation-anchor-" + tag)
            i = indices[0]
            test(src[i].count(old) == 1, "mutation-pattern-" + tag)
            mut = src[:]
            mut[i] = mut[i].replace(old, new)
            p = pathlib.Path(tmp).joinpath("probe" + str(n) + ".py")
            p.write_bytes(bytes([10]).join(x.encode("ascii") for x in mut) + bytes([10]))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            a = subprocess.run(cmd + [str(p), "check"], capture_output=True, timeout=45)
            test(a.returncode == 3 and a.stderr.startswith(b"AUDIT:"), "survived-" + str(n + 1) + "-" + tag)
    print(
        "PASS: SCHNABEL_2612_38562 WHEEL_CHI=4 DENSITY=601:3465 "
        "FIBER_QUOTIENTS_AND_DYADIC_PREFIX_OK MUTATIONS=" + str(len(ms)) + "_KILLED"
    )


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        sys.stderr.buffer.write(str(err).encode("ascii") + bytes([10]))
        sys.exit(3)
