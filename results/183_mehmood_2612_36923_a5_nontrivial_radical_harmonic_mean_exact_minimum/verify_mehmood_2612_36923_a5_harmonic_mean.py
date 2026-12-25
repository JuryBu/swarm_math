"""Exact rational verification for Mehmood arXiv:2612.36923v1 A5-radical branch."""
import itertools as it
import math
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as F


class Fail(Exception):
    pass


def check(ok, tag):
    if not ok:
        raise Fail(tag)


def perm(u, v):
    return tuple(u[j] for j in v)


def gen_group(gens, unit, op):
    seen = {unit}
    todo = [unit]
    while todo:
        a = todo.pop()
        for b in gens:
            c = op(a, b)
            if c not in seen:
                seen.add(c)
                todo.append(c)
    return seen


def ordelt(x, unit, op):
    a = unit
    for j in range(1, 121):
        a = op(a, x)
        if a == unit:
            return j
    raise Fail("order_cap")


def matmul_f5(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return tuple(z % 5 for z in (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h))


def recip(hist):
    return sum((F(v, k) for k, v in hist.items()), F(0))


def odddef(p):
    return F(15, 2) * F(p - 1, p) * F(p - 1, p)


def invdef(c):
    return F((1 << c) - 1, 4 << c)


def iddef(r):
    return F(r - 1, 2 * r)


def verify_core():
    e = tuple(range(5))
    gens = ((0, 2, 1, 4, 3), (0, 3, 4, 1, 2), (1, 0, 2, 4, 3))
    a5 = gen_group(gens, e, perm)
    check(len(a5) == 60 and all(perm(x, x) == e for x in gens), "a5_three_involutions")
    check(perm(gens[0], gens[2]) == (2, 0, 1, 3, 4), "composition")
    h = Counter(ordelt(x, e, perm) for x in a5)
    check(h == {1: 1, 2: 15, 3: 20, 5: 24} and recip(h) == F(599, 30), "a5_spectrum")
    # C2 x A5 direct product spectrum
    orders = Counter(math.lcm(i, j) for i in (1, 2) for j, cnt in h.items() for _ in range(cnt))
    check(recip(orders) == F(337, 10), "c2_x_a5")
    # Non-split double cover SL2(5) negative control
    sl25 = [v for v in it.product(range(5), repeat=4) if (v[0] * v[3] - v[1] * v[2]) % 5 == 1]
    hh = Counter(ordelt(x, (1, 0, 0, 1), matmul_f5) for x in sl25)
    check(hh == {1: 1, 2: 1, 3: 20, 4: 30, 5: 24, 6: 20, 10: 24}, "sl2_5_spectrum")
    check(recip(hh) == F(131, 5) and F(120, recip(hh)) == F(600, 131), "sl2_5_hm")
    # Exact defect comparisons
    target = recip(h) - F(60 * 337, 1200)
    check(target == F(187, 60) == iddef(2) + F(20, 12) + F(24, 20), "sharp_defect")
    check(odddef(3) == F(10, 3) > target and odddef(5) > odddef(3), "odd_char")
    check(invdef(2) == F(3, 16) and iddef(16) == F(15, 32), "char2_blocks")
    check(15 * invdef(2) + iddef(16) == F(105, 32) > target, "faithful_char2")
    check(F(600, 131) > F(1200, 337) > F(1764, 499) > F(3600, 1063), "thresholds")


def mutation_specs():
    return [
        ("return tuple(u[", "j] for j in v)", "j] for j in u)"),
        ("if c ", "not in seen:", "in seen and c not in todo and c != a:"),
        ("if a == ", "unit:", "x:"),
        ("a * f ", "+ b * h", "- b * h"),
        ("F(v, k) ", "for k, v in hist", "for v, k in hist"),
        ("F(15, 2) * F(p ", "- 1, p)", "+ 1, p)"),
        ("F((1 << c) - 1, ", "4 << c)", "2 << c)"),
        ("F(r ", "- 1, 2 * r)", "+ 1, 2 * r)"),
        ("(v[0] * v[3] ", "- v[1] * v[2]) % 5", "+ v[1] * v[2]) % 5"),
        ("math.", "lcm(i, j) for i in", "gcd(i, j) for i in"),
        ("recip(h) ", "- F(60 * 337, 1200)", "+ F(60 * 337, 1200)"),
        ("15 * invdef(2) ", "+ iddef(16)", "- iddef(16)"),
    ]


def run_mutants():
    src = pathlib.Path(__file__).read_text(encoding="ascii")
    flags = ["-B", "-S", "-O"] if sys.flags.optimize else ["-B", "-S"]
    with tempfile.TemporaryDirectory() as tmp:
        child = pathlib.Path(tmp).joinpath("mut.py")
        for pre, old, new in mutation_specs():
            anchor = pre + old
            check(src.count(anchor) == 1, "anchor_" + old)
            child.write_bytes(src.replace(anchor, pre + new, 1).encode("ascii"))
            run = subprocess.run([sys.executable] + flags + [str(child), "child"], capture_output=True)
            check(run.returncode == 7 and run.stdout.startswith(b"REJECT ") and not run.stderr, "esc_" + old)
    return len(mutation_specs())


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        verify_core()
        if len(sys.argv) == 1:
            killed = run_mutants()
            print("MEHMOOD_2612_36923_VERIFIED | hm_min=1200_over_337 | rigid=C2xA5 | mutants=" + str(killed))
    except Fail as err:
        print("REJECT " + str(err))
        return 7
    return 0


if __name__ == "__main__":
    sys.exit(main())
