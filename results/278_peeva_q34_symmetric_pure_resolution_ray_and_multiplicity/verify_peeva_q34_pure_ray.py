"""Independent exact verifier for Peeva Q3.4 symmetric pure resolution ray & exact multiplicity."""
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def exact_div(a, b):
    q, r = divmod(a, b)
    require(r == 0, "inexact")
    return q


def betti_primitive(n, a, b):
    seq = [0] + [a + b * j for j in range(n - 1)] + [2 * a + (n - 2) * b]
    dens = [math.prod(abs(x - y) for y in seq if y != x) for x in seq]
    scale = math.lcm(*dens)
    return tuple(exact_div(scale, z) for z in dens)


def v2(x):
    c = 0
    while x % 2 == 0:
        x = exact_div(x, 2)
        c += 1
    return c


def s2(x):
    return bin(x).count("1")


def check_core():
    require(betti_primitive(3, 2, 1) == (1, 5, 5, 1), "gorenstein_eq")
    require(betti_primitive(3, 1, 2) == (1, 2, 2, 1), "br_prim")
    require(sum(betti_primitive(4, 1, 2)) == 36, "n4_sum")
    require(betti_primitive(5, 1, 2) == (2, 5, 7, 7, 5, 2), "n5_prim")
    # Multiplicity doubling witness T oplus T
    b0 = betti_primitive(3, 2, 1)
    twice = tuple(2 * x for x in b0)
    require(sum(twice) == 24 and sum(b0) == 12 and twice != b0, "direct_sum_mult")

    # Verify strict excess for all 4 <= n <= 10, 1 <= a, b <= 6 with gcd(a,b)=1, a!=b (except (5,1,2) where L>=2)
    checked = 0
    for n in range(4, 11):
        thresh = (1 << n) + (1 << (n - 1))
        for a in range(1, 7):
            for b in range(1, 7):
                if a == b or math.gcd(a, b) != 1:
                    continue
                s = sum(betti_primitive(n, a, b))
                if (n, a, b) == (5, 1, 2):
                    require(s == 28 and 2 * s > thresh, "n5_walker")
                else:
                    require(s > thresh, "strict_bound")
                checked += 1

    # Verify 2-adic bound 2n - 5 - s2(n-2) - v2(n-1) >= n - 2 for 6 <= n <= 80
    for n in range(6, 81):
        lhs = 2 * n - 5 - s2(n - 2) - v2(n - 1)
        require(lhs >= n - 2, "v2_bound")
    return checked


MUTANTS = [
    ("2 * a + (n - 2) * b", "3 * a + (n - 2) * b"),
    ("twice = tuple(2 * x for x in b0)", "twice = tuple(3 * x for x in b0)"),
    ("(1 << n) + (1 << (n - 1))", "(1 << (n + 2))"),
    ("2 * n - 5 - s2(n - 2) - v2(n - 1)", "2 * n - 9 - s2(n - 2) - v2(n - 1)"),
    ("sum(betti_primitive(4, 1, 2)) == 36", "sum(betti_primitive(4, 1, 2)) == 34"),
    ("if (n, a, b) == (5, 1, 2):", "if (n, a, b) == (5, 1, 3):"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core()
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S"] + fl + [os.fspath(f), "--probe"],
                                   capture_output=True, timeout=60)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Peeva Q3.4 symmetric pure ray OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
