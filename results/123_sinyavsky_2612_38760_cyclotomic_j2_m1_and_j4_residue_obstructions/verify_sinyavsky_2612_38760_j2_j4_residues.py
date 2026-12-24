"""Independent exact rational and polynomial verification of J2 and J4 residue obstructions."""
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys


class Rejection(Exception):
    pass


def check(ok, tag):
    if not ok:
        raise Rejection(tag)


def div(a, b):
    return F(a, b)


def squaredata(u, v):
    return (u * u, v * v, (u + v) * (u + v)), u * u + u * v + v * v


def variance(k, s):
    return div((k * k - 1) * s, 12 * k * k)


def moments(a, k):
    aa, b, c = a
    inv = pow(c, -1, k)
    v2 = v4 = 0
    for x in range(k):
        for y in range(k):
            z = (-(aa * x + b * y) * inv) % k
            q, r = divmod(aa * x + b * y + c * z, k)
            if r:
                raise Rejection("MOMENT")
            t = q - (k - 1)
            v2 += t * t
            v4 += pow(t, 4)
    var = div(v2, k * k)
    check(var == variance(k, sum(i * i for i in a)), "MOMENT")
    return -120 * (div(v4, k * k) - 3 * var * var)


def fpoly(u, k):
    c = (2, 8, -24, -48, 206, -216, 72) if u == 1 else (2, 32, -264, 48, 4886, -14784, 12672)
    t = 0
    for x in c:
        t = t * k + x
    return t


def dsum(u, v):
    f = -div(v * v - 1, 12)
    g = div((v * v - 1) * (v * v + 11), 720)
    if u == 1:
        aa, bb = g, f + 4 * g
    else:
        aa, bb = div(g, 4) - div(f, 16) + div(v * v - 1, 64), f + 2 * g
    a, k = squaredata(u, v)
    res = div(1, 144) + (div(u * u, v * v) + div(v * v, u * u)) * div(1, 240)
    res -= div(k * k, 144) * (div(1, u * u) + div(1, v * v))
    res -= div(pow(k, 4), 720 * u * u * v * v)
    return -res + div(k * k * aa + div(k * u * bb, 2), v * v) + (div(k * k, 64) if u == 2 else 0)


def fromd(u, v):
    a, k = squaredata(u, v)
    return div((pow(k, 4) - 1) * sum(pow(x, 4) for x in a), k * k) - div(2880 * a[0] * a[1] * a[2] * dsum(u, v), k)


def fftd(u, v):
    a, k = squaredata(u, v)

    def tt(t):
        return 6 * t * (k - t) - (k * k - 1)

    return div(sum(tt((u * i) % k) * tt((v * i) % k) for i in range(k)), 144 * k)


def j2probe():
    for a, k in [((1, 1, 4), 3), ((1, 3, 11), 5), ((1, 4, 9), 7)]:
        vals = [sum(t * b for t, b in zip(p, a)) for p in product(range(k), repeat=3)]
        e = [div(t, k) for t in vals if t % k == 0]
        mean = div(sum(e), len(e))
        check(div(sum((x - mean) * (x - mean) for x in e), len(e)) == variance(k, sum(b * b for b in a)), "J2")


def j4probe():
    for u, v in [(1, 2), (1, 3), (2, 3), (2, 5)]:
        a, k = squaredata(u, v)
        check(k * k * moments(a, k) == fpoly(u, k), "J4")
        check(fromd(u, v) == fpoly(u, k), "J4")
        check(fftd(u, v) == dsum(u, v), "J4")


def finite(limit):
    rows = []
    for u in range(1, limit):
        if 3 * u * u >= limit:
            break
        for v in range(u + 1, limit):
            a, k = squaredata(u, v)
            if k > limit:
                break
            if gcd(u, v) != 1:
                continue
            val = moments(a, k)
            check(val.denominator != 1, "FINITE")
            rows.append((k, u, v, val.denominator))
    return sorted(rows)


def equations(limit):
    rows = []
    for k in range(5, limit + 1, 2):
        for x in range(1, k):
            for y in range(x, 2 * k):
                z = 2 * k - x - y
                if z < y:
                    break
                if all(gcd(t, k) == 1 for t in (x, y, z)) and (x * x + y * y + z * z) % (k * k) == 0:
                    rows.append((k, (x, y, z)))
    return sorted(rows)


def plus(*args):
    out = [0] * max(map(len, args))
    for a in args:
        for i, x in enumerate(a):
            out[i] += x
    while len(out) > 1 and not out[-1]:
        out.pop()
    return out


def times(*args):
    ans = [1]
    for a in args:
        out = [0] * (len(ans) + len(a) - 1)
        for i, x in enumerate(ans):
            for j, y in enumerate(a):
                out[i + j] += x * y
        ans = out
    return plus(ans)


def compose(co, k):
    out = [0]
    for c in co:
        out = plus(times(out, k), [c])
    return out


def polynomial(u):
    a, b, c = [u * u], [0, 0, 1], [u * u, 2 * u, 1]
    k = [u * u, u, 1]
    dscaled = [0, 48, 96, 100, 60, 12, 4] if u == 1 else [720, 954, 789, 320, 90, 6, 1]
    pol = [2, 8, -24, -48, 206, -216, 72] if u == 1 else [2, 32, -264, 48, 4886, -14784, 12672]
    s4 = plus(*(times(z, z, z, z) for z in (a, b, c)))
    lhs = times([1440], k, k, compose(pol, k))
    rhs = plus(times([1440], plus(times(k, k, k, k), [-1]), s4), times([-2880], a, b, c, dscaled, k))
    check(lhs == rhs, "POLY")
    v2 = [0, 0, 1]
    rscaled = plus(
        times([5 * u * u], v2),
        [3 * pow(u, 4)],
        times([3], v2, v2),
        times([-5], k, k, plus(v2, [u * u])),
        times([-1], k, k, k, k),
    )
    fscaled = times([-60], plus(v2, [-1]))
    gscaled = times(plus(v2, [-1]), plus(v2, [11]))
    if u == 1:
        a64 = times([64], gscaled)
        b64 = times([64], plus(fscaled, times([4], gscaled)))
    else:
        a64 = plus(times([16], gscaled), times([-4], fscaled), times([720], plus(v2, [-1])))
        b64 = times([64], plus(fscaled, times([2], gscaled)))
    expected = times([64 * u * u], v2, dscaled)
    got = plus(
        times([-128], rscaled),
        times([2 * u * u], k, k, a64),
        times([u * u * u], k, b64),
        times([1440 * u * u if u == 2 else 0], v2, k, k),
    )
    check(expected == got, "POLY")


def probe(tag):
    if tag == "J2":
        j2probe()
    elif tag == "J4":
        j4probe()
    elif tag == "POLY":
        polynomial(1)
        polynomial(2)
    else:
        raise RuntimeError("unknown probe")


MUTATIONS = [
    ("J2", "(k * k - 1) * s", "(k * k + 1) * s"),
    ("J2", "12 * k * k)", "6 * k * k)"),
    ("J4", "q - (k - 1)", "q - (k + 1)"),
    ("J4", "- 3 * var * var", "- 2 * var * var"),
    ("J4", "return -120 *", "return 120 *"),
    ("J4", "v * v + 11", "v * v + 10"),
    ("J4", "f + 4 * g", "f + 3 * g"),
    ("J4", "div(v * v - 1, 64)", "div(v * v - 1, 32)"),
    ("J4", "f + 2 * g", "f - 2 * g"),
    ("J4", "div(k * k, 64)", "div(k * k, 32)"),
    ("J4", "720 * u * u * v * v", "360 * u * u * v * v"),
    ("J4", "div(2880 * a[0]", "div(1440 * a[0]"),
    ("J4", "div(1, 240)", "div(1, 120)"),
    ("J4", "6 * t * (k - t)", "4 * t * (k - t)"),
    ("J4", "(2, 32, -264", "(2, 32, -263"),
    ("J4", "206, -216, 72)", "206, -216, 73)"),
    ("POLY", "720, 954, 789", "720, 953, 789"),
    ("POLY", "times([-128], rscaled)", "times([-127], rscaled)"),
]


def controls():
    import ast
    src = Path(__file__).read_bytes().decode("ascii")
    check(not any(chr(i) in src for i in (47, 92)), "FORMAT")
    check(
        not any(
            isinstance(n, (ast.Assert, ast.Pow)) or (isinstance(n, ast.Constant) and isinstance(n.value, float))
            for n in ast.walk(ast.parse(src))
        ),
        "FORMAT",
    )
    head, marker, tail = src.partition("MUTATIONS = [")
    with TemporaryDirectory() as tmp:
        for i, (tag, old, new) in enumerate(MUTATIONS):
            check(head.count(old) == 1, "PATCH" + str(i))
            p = Path(tmp).joinpath("m" + str(i) + ".py")
            p.write_bytes((head.replace(old, new, 1) + marker + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            run = subprocess.run(
                args + [str(p), tag],
                capture_output=True,
                timeout=30,
                env=dict(os.environ, PYTHONUTF8="0"),
            )
            ok = run.returncode == 23 and run.stdout == ("REJECT " + tag + chr(10)).encode("ascii") and not run.stderr
            check(ok, "CONTROL" + str(i) + " " + repr((run.returncode, run.stdout, run.stderr)))
    return len(MUTATIONS)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2:
        try:
            probe(sys.argv[1])
        except Rejection as e:
            t = str(e)
            if sys.argv[1] == "J4" and t == "MOMENT":
                t = "J4"
            print("REJECT " + t)
            return 23
        print("SURVIVED")
        return 0
    for tag in ("J2", "J4", "POLY"):
        probe(tag)
    f65 = finite(65)
    check(sorted((k, squaredata(u, v)[0]) for k, u, v, d in f65) == equations(65), "ENUM")
    f150 = finite(150)
    killed = controls()
    print(
        "PASS: SINYAVSKY_2612_38760 M1_ALL_K_OK U1_U2_RESIDUE_POLY_OK "
        "K65=" + str(len(f65)) + " K150=" + str(len(f150))
        + " MUTATIONS=" + str(killed) + "_KILLED"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
