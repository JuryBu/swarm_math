"""Independent exact verifier for Ozawa 2611.29175v4 Q9.2 two-bridge subquestion."""
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def check_core():
    checked = 0
    for p in range(3, 100, 2):
        for q in range(2, p, 2):
            if math.gcd(p, q) != 1:
                continue
            a, b = p, q
            c = 0
            while b:
                k, r = divmod(a, b)
                c += k
                a, b = b, r
            ns, neg = [], 0
            a, b = p, q
            while b:
                k = divmod(a + b, 2 * b)[0]
                r = a - 2 * b * k
                ns.append(k)
                neg += int(r < 0)
                a, b = b, abs(r)
            require(len(ns) % 2 == 0 and min(ns) > 0, "even_cf")
            require(2 * sum(ns) - neg == c, "suzuki_tran_c")
            require((sum(ns) == c - 1) == (p == q + 1), "torus_iff")
            bound = sum(ns) + 2 * sum(u * v for i, u in enumerate(ns[::2]) for v in ns[1::2][i:])
            require(2 * bound <= c * c - 1, "q92_bound")
            checked += 1
    return checked


MUTANTS = [
    ("neg += int(r < 0)", "neg += int(r > 0)"),
    ("c += k", "c += k + 1"),
    ("2 * sum(ns) - neg == c", "2 * sum(ns) + neg == c"),
    ("(sum(ns) == c - 1) == (p == q + 1)", "(sum(ns) == c - 1) == (p == q + 3)"),
    ("2 * bound <= c * c - 1", "2 * bound <= c * c - 99"),
    ("bound = sum(ns) + 2 * sum(", "bound = sum(ns) + 4 * sum("),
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
    print("Ozawa Q9.2 two-bridge bound OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
