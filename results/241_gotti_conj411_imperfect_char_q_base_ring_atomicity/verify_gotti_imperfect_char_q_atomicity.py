"""Independent exact verifier for Gotti 1801.06779v4 Conj 4.11 non-perfect char q atomicity."""
import math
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


def valley(d, q):
    k = 1
    while d % q == 0:
        d = divmod(d, q)[0]
        k *= q
    return k


def semigroup(p, q, n):
    lim = pow(q, n)
    hit = {0}
    for i in range(n + 1):
        a = pow(p, i) * pow(q, n - i)
        for k in range(a, lim + 1):
            if k - a in hit:
                hit.add(k)
    return hit


def denominator_test(p, q, d, u):
    rem = d
    v = 0
    while rem % q == 0:
        rem = divmod(rem, q)[0]
        v += 1
    return u <= v or pow(p, u - v) <= rem


def verify_core():
    checked = 0
    for q in (3, 5, 7):
        for d in range(1, q * q + 2):
            low = next(j for j in range(1, d + 1) if math.comb(d, j) % q)
            ck(low == valley(d, q), "Frobenius lowest binomial exponent")
            checked += 1
        for n in (1, 2, 3):
            h = semigroup(2, q, n)
            scale = pow(q, n)
            ck(scale in h and pow(2, n) in h, "Monoid generators")
            for t in range(1, n + 1):
                ck(pow(q, n - t) not in h, "No negative q-powers in M")
            ck(all(s % 2 == 0 for s in h if s < scale), "Small-element p-divisibility")
            for d in range(1, scale + 1):
                if d in h:
                    ck(denominator_test(2, q, d, n), "Monoid denominator bound")
            ck(not denominator_test(2, q, 1, 1), "Denominator bound sharpness")
    return checked


def mutations():
    return [
        ("k *= q", "k += q"),
        ("pow(p, u - v) <= rem", "pow(p, u - v) < rem"),
        ("u <= v or", "u <= v + 1 or"),
        ("range(a, lim + 1)", "range(a, lim)"),
        ("pow(p, i) * pow(q, n - i)", "pow(q, i) * pow(q, n - i)"),
        ("s % 2 == 0 for s in h", "s % 3 == 0 for s in h"),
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
    checked = verify_core()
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
    print("Gotti imperfect char-q atomicity checks:", checked, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
