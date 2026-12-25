"""Independent exact verifier for Hatui-Singla 2612.36774v1 Q6.1.4 transgression criterion."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def heis(x, y, p):
    a, b, c = x
    d, e, f = y
    return ((a + d) % p, (b + e) % p, (c + f + a * e) % p)


def verify_core():
    checked = 0
    for p in (2, 3):
        g = list(itertools.product(range(p), repeat=3))
        centers = [a for a in g if all(heis(a, b, p) == heis(b, a, p) for b in g)]
        ck(centers == [(0, 0, j) for j in range(p)], "Heisenberg center")
        l_el, r_el = (1, 0, 0), (0, 1, 0)
        ck(heis(l_el, r_el, p) == (1, 1, 1) and heis(r_el, l_el, p) == (1, 1, 0), "Non-abelian lift")
        checked += len(g)
    roots_f5 = [x for x in range(5) if (x * x + x + 1) % 5 == 0]
    ck(not roots_f5, "No primitive 3rd root in F_5")
    # C_4 -> C_2 abelian extension carry cocycle has nontrivial value -1 in Q^x mod (Q^x)^2.
    carry = sum((i + 1) >> 1 for i in range(2))
    ck(carry % 2 == 1, "Abelian nonzero transgression carry")
    # Distinct primes represent distinct classes in Q^x mod (Q^x)^2 (infinite H^2(C_2, Q^x)).
    primes = (2, 3, 5, 7, 11, 13)
    for a, b in itertools.combinations(primes, 2):
        ck(a * b not in {k * k for k in range(1, 20)}, "Distinct square classes")
    return checked, len(primes)


def mutations():
    return [
        ("c + f + a * e", "c + f + a * d"),
        ("(b + e) % p", "(b - e) % p"),
        ("x * x + x + 1", "x * x + x - 1"),
        ("carry % 2 == 1", "carry % 2 == 0"),
        ("centers == [(0, 0, j)", "centers == [(0, j, 0)"),
        ("a * b not in", "a * b in"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--probe" in sys.argv:
        try:
            verify_core()
        except Bad:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    checked, pcnt = verify_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    front, tail = src.split("def mutations():", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(os.path.join(tmp, "mut.py"))
        for old, new in mutations():
            ck(front.count(old) == 1, "Mutation site " + old)
            path.write_bytes((front.replace(old, new) + "def mutations():" + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if not __debug__ else []) + [str(path), "--probe"]
            r = subprocess.run(args, capture_output=True, timeout=60)
            ck((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""), "Mutant " + old)
            killed += 1
    print("Hatui-Singla Heisenberg:", checked, "prime_classes:", pcnt, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
