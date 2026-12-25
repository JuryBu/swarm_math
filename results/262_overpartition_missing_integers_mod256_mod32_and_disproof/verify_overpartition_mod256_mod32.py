"""Independent exact verifier for Li 2612.39719v1 mod-256 and mod-32 overpartition congruences."""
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


def poly_mul(a, b, deg, mod):
    out = [0] * (deg + 1)
    for i, ai in enumerate(a):
        if ai:
            lim = deg + 1 - i
            for j in range(lim):
                out[i + j] = (out[i + j] + ai * b[j]) % mod
    return out


def build_f(deg, mod):
    f = [0] * (deg + 1)
    f[0] = 1
    for j in range(1, deg + 1):
        # Multiply by (1 + 3 q^j)
        nf = f[:]
        for i in range(deg + 1 - j):
            nf[i + j] = (nf[i + j] + 3 * f[i]) % mod
        # Divide by (1 + q^j) via recurrence
        for i in range(j, deg + 1):
            nf[i] = (nf[i] - nf[i - j]) % mod
        f = nf
    return f


def div_stats(n):
    sig = 0
    cnt = 0
    for e in range(1, n + 1):
        if n % e == 0:
            sig += e
            cnt += 1
    root = math.isqrt(n)
    sq = 1 if root * root == n else 0
    r2 = sum(1 for a in range(1, root + 1) for b in range(1, root + 1) if a * a + b * b == n)
    r_quad = sum(1 for a in range(1, root + 1) for b in range(1, root + 1) if a * a + 2 * b * b == n)
    return sig, cnt, sq, r2, r_quad


def verify_core():
    max_n = 45
    deg = 4 * max_n
    f1 = build_f(deg, 256)
    f2 = poly_mul(f1, f1, deg, 256)
    f4 = poly_mul(f2, f2, deg, 256)
    f8 = poly_mul(f4, f4, deg, 256)

    checks = 0
    cur = f4
    for m in range(5):
        for n in range(1, max_n + 1, 2):
            sig, d, _, _, _ = div_stats(n)
            delta = (cur[4 * n] - cur[n]) % 256
            want = (96 * (sig + d) + 64 * m * d) % 256
            ck(delta == want, "Mod 256 formula")
            checks += 1
        cur = poly_mul(cur, f8, deg, 256)

    cur = f1
    for m in range(6):
        for n in range(1, max_n + 1, 2):
            _, d, sq, r2, r_quad = div_stats(n)
            delta = (cur[4 * n] - cur[n]) % 32
            want = (8 * (d + r2 + 2 * r_quad) - 12 * sq) % 32
            ck(delta == want, "Mod 32 formula")
            checks += 1
        cur = poly_mul(cur, f4, deg, 256)

    ck((f4[84] - f4[21]) % 256 == 128, "Counterexample N=21 k=4 gives 128 mod 256")
    ck((f4[28] - f4[7]) % 128 == 64, "Counterexample N=7 k=4 gives 64 mod 128")
    ck((f1[4] - f1[1]) % 32 == 28, "Odd square N=1 gives -4 mod 32")
    ck(div_stats(45)[1] == 6, "Composite N=45 has d=6")
    ck(checks == 253, "253 odd-index congruences verified")
    return checks, (f4[84] - f4[21]) % 256


def mutations():
    return [
        ("3 * f[i]", "2 * f[i]"),
        ("- 12 * sq", "- 4 * sq"),
        ("+ 64 * m * d", "+ 32 * m * d"),
        ("96 * (sig + d)", "64 * (sig + d)"),
        ("a * a + 2 * b * b == n", "a * a + 3 * b * b == n"),
        ("nf[i] - nf[i - j]", "nf[i] + nf[i - j]"),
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
    res = verify_core()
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
    print("Overpartition mod256_mod32 checks_c21:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
