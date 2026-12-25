import itertools as it
from math import gcd
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory


def need(flag):
    if not flag:
        raise ValueError("mathematical check")


def prim(a, b, e, s):
    left = gcd(a, b * b - e * b - s)
    right = gcd(2 * a, 2 * e * s * b + 1)
    return left == 1 and right == 1


def trim(poly, p):
    z = [x % p for x in poly]
    while z and z[-1] == 0:
        z.pop()
    return tuple(z)


def add(f, g, p):
    return trim([a + b for a, b in it.zip_longest(f, g, fillvalue=0)], p)


def square(g, p):
    z = [0] * (2 * len(g))
    for i, u in enumerate(g):
        for j, v in enumerate(g):
            z[i + j] += u * v
    return trim(z, p)


def irred(f, p):
    f = trim(f, p)
    if len(f) < 2:
        return False
    if len(f) == 2:
        return True
    for root in range(p):
        value = 0
        for c in reversed(f):
            value = (value * root + c) % p
        if value == 0:
            return False
    if len(f) <= 4:
        return True
    need(len(f) == 5)
    for a, b in it.product(range(p), repeat=2):
        h = list(f)
        for j in (4, 3, 2):
            h[j - 1] -= b * h[j]
            h[j - 2] -= a * h[j]
        if h[0] % p == 0 and h[1] % p == 0:
            return False
    return True


def verify_all():
    signs = list(it.product((-1, 1), repeat=2))
    for a in range(1, 16):
        for b, (e, s) in it.product(range(a), signs):
            h = [-b * b + e * b + s, a * (e - 2 * b), -a * a]
            h2 = [2 * e * s * b + 1, 2 * e * s * a]
            need(prim(a, b, e, s) == (gcd(*h) == gcd(*h2) == 1))
        bad = [b for b in range(a) if not any(prim(a, b, e, s) for e, s in signs)]
        need(bad == ([2, 13] if a == 15 else []))
    need(not irred((), 3) and not irred((2,), 3) and irred((2, 2), 3))
    need(not irred((1, 0, 2, 0, 1), 3) and irred((1, 1, 0, 0, 1), 2))
    for p in (2, 3, 5):
        fs = [(a, b, 1) for a, b in it.product(range(p), repeat=2) if irred((a, b, 1), p)]
        need(2 * len(fs) == p * (p - 1))
        answer = {}
        for f in fs:
            count = 0
            for z in it.product(range(p), repeat=3):
                g = trim(z, p)
                if g and irred(add(f, g, p), p) and irred(add(f, square(g, p), p), p):
                    count += 1
            answer[f] = count
        if p == 2:
            need(list(answer.values()) == [0])
        if p == 3:
            need(list(answer.values()) == [0, 0, 0])
        if p == 5:
            need(list(answer.values()) == [17, 17, 17, 24, 24, 24, 17, 17, 24, 24])


# mutation catalogue
def mutations():
    return [
        ("and right == 1", "or right == 1"),
        ("b * b - e * b - s", "b * b - e * b + s"),
        ("right = gcd(2 * a, 2 * e * s * b + 1)", "right = gcd(2 * a, 2 * e * b + 1)"),
        ("a + b for a, b", "a - b for a, b"),
        ("z[i + j] += u * v", "z[i + j] += u + v"),
        ("if len(f) < 2:", "if len(f) < 1:"),
        ("h[j - 2] -= a * h[j]", "h[j - 2] -= a * h[j - 1]"),
        ("if g and irred", "if irred"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--child":
        try:
            verify_all()
        except ValueError as exc:
            if str(exc) != "mathematical check":
                raise
            print("REJECT")
            return 23
        return 0
    verify_all()
    src = Path(__file__).read_bytes().decode("ascii")
    head, sep, tail = src.partition("# mutation catalogue")
    need(bool(sep))
    jobs = mutations()
    with TemporaryDirectory() as tmp:
        dst = Path(tmp).joinpath("variant.py")
        for old, new in jobs:
            need(head.count(old) == 1)
            code = head.replace(old, new) + sep + tail
            compile(code, "variant", "exec")
            dst.write_bytes(code.encode("ascii"))
            for opt in ([], ["-O"]):
                args = [sys.executable, "-B", "-S"] + opt + [str(dst), "--child"]
                res = run(args, capture_output=True, timeout=20)
                if res.returncode != 23 or res.stderr or res.stdout != ("REJECT" + chr(10)).encode("ascii"):
                    print("SURVIVED", old, opt, res.returncode)
                    return 1
    print("SUN_A185636_VERIFIED MUTANTS_KILLED=" + str(len(jobs)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
