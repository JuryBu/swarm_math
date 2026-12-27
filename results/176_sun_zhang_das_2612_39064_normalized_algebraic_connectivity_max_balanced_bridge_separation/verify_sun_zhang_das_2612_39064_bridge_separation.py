"""Exact integer verification for Sun-Zhang-Das arXiv:2612.39064v1 Section 5 Problem 2."""
import subprocess
import sys
import tempfile
from pathlib import Path


class CheckFail(Exception):
    pass


def ck(cond):
    if not cond:
        raise CheckFail()


def params(r):
    s = 6 * r - 1
    d = 16 * r * r - 4 * r + 1
    t = 2 * r * d
    n = 2 * s * t
    return s, d, t, n


def verify_separation():
    for r in (100, 101, 150, 210):
        s, d, t, n = params(r)
        ck(s == 4 * r + 2 * r - 1 and d == (4 * r) * (4 * r - 1) + 1)
        ck(n == 4 * r * s * d and n % 2 == 0)
        b1 = (n - s - 1) >> 1
        ck(n == s + b1 + b1 + 1)
        # Upper bound for H^natural cleared of denominators
        ck(4 * n < 2 * r * (2 * b1 * (b1 + 1) + 1))
        # Complement variance bound for H^natural
        va = b1 * (s + b1 - 1) - 1
        vb = (b1 + 1) * (s + b1)
        ck(vb - va == n)
        ck(2 * (va + vb) == 2 * (n - s) * s + (n - s) * (n - s - 2) - 1)
        ck(2 * (va + vb - 3) > (n - s) * n)
        # Zone 1 and Zone 2 cleared inequality: 4*n*r^2 > T^2
        ck(4 * n * r * r > t * t)
        # Zone 3 boundary cleared inequality: 3*n > (48r - 7)*(6r - 2)
        ck(3 * n > (48 * r - 7) * (6 * r - 2))
        # Exhaustive check of critical even sum h = s - 1 over all valid (k, l)
        for k in range(2, s - 1):
            ell = s - 1 - k
            if ell < 1:
                continue
            dk = k * (k - 1) + 1
            main_term = dk * (ell + 1) + ell * (ell + 1)
            ck(main_term + 20 * r + 10 < t - r * r)


def mutation_specs():
    return [
        ("s = 6 * r ", "- 1", "+ 1"),
        ("d = 16 * r * r ", "- 4 * r + 1", "+ 4 * r + 1"),
        ("t = 2 * r ", "* d", "+ d"),
        ("b1 = (n - s ", "- 1) >> 1", "+ 3) >> 1"),
        ("va = b1 * (s + b1 ", "- 1) - 1", "- 1) + 1"),
        ("ck(4 * n * r * r ", "> t * t)", "< t * t)"),
        ("dk = k * (k ", "- 1) + 1", "+ 1) + 1"),
        ("ck(3 * n ", "> (48 * r - 7)", "< (48 * r - 7)"),
    ]


def run_mutants():
    src = Path(__file__).read_text(encoding="ascii")
    flags = ["-B", "-S", "-O"] if sys.flags.optimize else ["-B", "-S"]
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp).joinpath("mut.py")
        for pre, old, new in mutation_specs():
            anchor = pre + old
            ck(src.count(anchor) == 1)
            out.write_bytes(src.replace(anchor, pre + new, 1).encode("ascii"))
            res = subprocess.run([sys.executable] + flags + [str(out), "check"], capture_output=True)
            ck(res.returncode == 39 and res.stdout == b"" and res.stderr == b"")
    return len(mutation_specs())


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "check":
        try:
            verify_separation()
        except CheckFail:
            return 39
        return 0
    verify_separation()
    killed = run_mutants()
    print("SUN_ZHANG_DAS_2612_39064_VERIFIED | r=100,101,150,210 | zones=4 | mutants=" + str(killed))
    return 0


if __name__ == "__main__":
    sys.exit(main())
