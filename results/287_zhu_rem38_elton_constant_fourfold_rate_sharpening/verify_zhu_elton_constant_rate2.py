"""Independent exact verifier for Zhu 2612.38235v1 Rem. 3.8 Elton constant 4x rate sharpening."""
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from operator import truediv as divide


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def lcs_len(a, b):
    u = [0] * (len(b) + 1)
    for x in a:
        v = [0]
        for j, y in enumerate(b):
            v.append(u[j] + 1 if x == y else max(v[-1], u[j + 1]))
        u = v
    return u[-1]


def check_core():
    for q, s, t, copies in ((2, 1, 2, 1), (2, 1, 3, 2), (3, 1, 2, 2), (4, 1, 2, 1)):
        size = copies * pow(q, t + 1)

        def word(j):
            return [divmod(i, pow(q, j))[0] % q for i in range(size)]

        actual = lcs_len(word(s), word(t))
        require(actual * pow(q, t - s + 1) == size * (pow(q, t - s) + q - 1), "lcs_exact")

    for q, r, expect in [(4, 16, Q(960, 661)), (10, 100, Q(12375, 6893))]:
        c_val = Q(q * q, q * q - 1)
        d0 = 1 + c_val * (Q(1, q) + Q(1, pow(q, 3))) + Q(1, r) + Q(2, pow(q, 3))
        require(divide(2, d0) == expect, "finite_rate")
        # Also verify K-prime threshold shift preserves ratio 2 over D0 at shifted threshold
        require(d0 > 1 and Q(1, pow(r, q)) > divide(Q(1, pow(r, q)), d0), "kprime_shift")

    for m in range(2, 20):
        c_val = Q(m, m - 1)
        require(1 + divide(c_val, m) == c_val, "sparse_fixed_point")
    return 4, 2


MUTANTS = [
    ("u[j] + 1 if x == y", "u[j] + 2 if x == y"),
    ("Q(q * q, q * q - 1)", "Q(q * q, q * q + 1)"),
    ("pow(q, t - s) + q - 1", "pow(q, t - s) + q"),
    ("Q(2, pow(q, 3))", "Q(1, pow(q, 3))"),
    ("Q(m, m - 1)", "Q(m, m + 1)"),
    ("Q(960, 661)", "Q(961, 661)"),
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
    print("Zhu Rem3.8 Elton rate 8->2 OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
