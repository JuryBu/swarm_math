import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def ck(v, label):
    if not v:
        raise SystemExit("CHECK " + label)


def product(n):
    f = [1] + [0] * n
    for j in range(1, n + 1):
        g = f[:]
        for i in range(j, n + 1):
            g[i] = f[i] + 3 * f[i - j] - g[i - j]
        f = g
    return f


def mul(f, g):
    return [sum(f[i] * g[n - i] for i in range(n + 1)) for n in range(len(f))]


def divisors(n):
    e = [i for i in range(1, n + 1) if n % i == 0]
    return len(e), sum(e)


def local_terms(n):
    e = [0]
    s = [0]
    h = [0]
    for i in range(1, n + 1):
        count, sigma = divisors(i)
        e.append(count)
        s.append((-1 if i % 2 else 1) * sum(j for j in range(1, i + 1) if i % j == 0 and j % 4))
        h.append(sigma)
    return e, s, h


def closed4(n):
    e, s, h = local_terms(n)
    ee = mul(e, e)
    se = mul(s, e)
    return [int(i == 0) + 8 * s[i] + 48 * e[i] - 32 * h[i] + 128 * (ee[i] + se[i]) for i in range(n + 1)]


def odd_value(n, m):
    count, sigma = divisors(n)
    square = int(math.isqrt(n) * math.isqrt(n) == n)
    return 32 * (3 * count - sigma) + 64 * m * square


def factor_exponents(n):
    f = []
    p = 3
    while p * p <= n:
        a = 0
        while n % p == 0:
            n = divmod(n, p)[0]
            a += 1
        if a:
            f.append((p, a))
        p += 2
    if n > 1:
        f.append((n, 1))
    return f


def classified(n, m):
    f = factor_exponents(n)
    odd = [(p, a) for p, a in f if a % 2]
    if not odd:
        omega = sum(a >> 1 for p, a in f if p % 4 == 3)
        return (m + omega) % 2 == 1
    if n % 4 == 1:
        return True
    special = len(odd) == 1 and odd[0][1] % 4 == 1 and odd[0][0] % 4 == 3
    return not special


def tower(t):
    b = 1 << (t + 1)
    c = (1 if t == 2 else -1) * (1 << (t + 2))
    return [1, b, b + c, 2 * c, c] + [0] * 8


def check_math():
    for t in range(2, 9):
        n = 1 << t
        coeff = tower(t)
        for j, v in enumerate(coeff):
            direct = (math.comb(n, j) << j) if j <= n else 0
            ck((direct - v) % (1 << (t + 4)) == 0, "tower")
    limit = 400
    f = product(limit)
    f2 = mul(f, f)
    f4 = mul(f2, f2)
    f5 = mul(f4, f)
    ck((f[5], f5[5], f[20], f5[20]) == (8, 952, 232, 12949368), "pointwise")
    rhs = closed4(limit)
    ck(all((a - b) % 256 == 0 for a, b in zip(f4, rhs)), "closed256")
    step = mul(f4, f4)
    g = f4
    for m in range(6):
        for i in range(1, 101, 2):
            diff = g[4 * i] - g[i]
            want = odd_value(i, m)
            ck((diff - want) % 128 == 0, "odd-formula")
            ck(classified(i, m) == (diff % 128 == 0), "three-cases")
        if m != 5:
            g = mul(g, step)
    for i in range(1, 600, 2):
        for m in [0, 1]:
            ck(classified(i, m) == (odd_value(i, m) % 128 == 0), "arithmetic")


def changes():
    return [
        ("3 * f[i - j] - ", "g[i - j]", "2 * f[i - j] - g[i - j]", "pointwise"),
        ("3 * f[i - j] ", "- g[i - j]", "3 * f[i - j] + g[i - j]", "pointwise"),
        ("range(1, n + 1) if ", "n % i == 0", "range(1, n + 1) if n % i == 1", "closed256"),
        ("return len(e), ", "sum(e)", "return len(e), 1 + sum(e)", "closed256"),
        ("s.append((-1 if ", "i % 2 else 1)", "s.append((1 if i % 2 else -1)", "closed256"),
        ("i % j == 0 ", "and j % 4", "i % j == 0 and j % 2", "closed256"),
        ("int(i == 0) + ", "8 * s[i]", "int(i == 0) + 16 * s[i]", "closed256"),
        ("+ 48 * e[i] - ", "32 * h[i]", "+ 16 * e[i] - 32 * h[i]", "closed256"),
        ("48 * e[i] - ", "32 * h[i]", "48 * e[i] + 32 * h[i]", "closed256"),
        ("128 * (ee[i]", " + se[i])", "128 * (0 + se[i])", "closed256"),
        ("(ee[i] + ", "se[i])", "(ee[i] + 0)", "closed256"),
        ("int(math.isqrt(n) * ", "math.isqrt(n) == n)", "int(math.isqrt(n) * math.isqrt(n) != n)", "odd-formula"),
        ("32 * (3 * count ", "- sigma)", "32 * (count - sigma)", "odd-formula"),
        ("(3 * count - ", "sigma)", "(3 * count + sigma)", "odd-formula"),
        ("+ 64 * m * ", "square", "+ 32 * m * square", "odd-formula"),
        ("if n % 4 ", "== 1:", "if n % 4 == 3:", "three-cases"),
        ("(m + omega) % 2 ", "== 1", "(m + omega) % 2 == 0", "three-cases"),
        ("a >> 1 for p, a in f ", "if p % 4 == 3", "a >> 1 for p, a in f if p % 4 == 1", "three-cases"),
        ("odd[0][1] % 4 ", "== 1", "odd[0][1] % 4 == 3", "three-cases"),
        ("b = 1 << ", "(t + 1)", "b = 1 << t", "tower"),
        ("1 if t == 2 ", "else -1", "-1 if t == 2 else 1", "tower"),
        ("(1 << (t + ", "2))", "(1 << (t + 3))", "tower"),
        ("b + c, 2 * c, ", "c]", "b + c, c, c]", "tower"),
        ("return not ", "special", "return special", "three-cases"),
    ]


def run_mutations():
    src = Path(__file__).read_bytes()
    ck(src.isascii() and src.endswith(bytes([10])) and 13 not in src, "physical-format")
    ck(max(map(len, src.splitlines())) <= 115, "width")
    ck(all(bytes([i]) not in src for i in [47, 92]), "forbidden-char")
    ck(bytes([42, 42]) not in src, "double-star")
    code = src.decode("ascii")
    total = 0
    with tempfile.TemporaryDirectory() as tmp:
        dest = os.path.join(tmp, "test_mutant.py")
        for a, b, replacement, tag in changes():
            anchor = a + b
            ck(code.count(anchor) == 1, "unique-anchor:" + anchor)
            with open(dest, "wb") as fh:
                fh.write(code.replace(anchor, replacement).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [dest, "probe"]
            proc = subprocess.run(args, capture_output=True)
            err = proc.stderr.decode("ascii").strip()
            ck(proc.returncode == 1 and err.startswith("CHECK "), "survivor:" + anchor + ":" + err)
            ck(err == "CHECK " + tag, "unexpected:" + anchor + ":" + err)
            total += 1
    return total


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    check_math()
    if len(sys.argv) > 1 and sys.argv[1] == "probe":
        return
    print("LI_2612_39719_VERIFIED Q400_ODD300_TOWER28 MUTANTS_KILLED=" + str(run_mutations()))


if __name__ == "__main__":
    main()
