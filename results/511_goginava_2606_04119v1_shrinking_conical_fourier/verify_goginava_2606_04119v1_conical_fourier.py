"""Exact finite checks of integer cutoffs, interpolation, phase masks and covering."""
import ast
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


def need(test):
    if not test:
        raise ValueError("failed check")


def aperture(n):
    if n in (4, 16, 64):
        return F(1)
    return F(1, 2 * n)


def region(m, n):
    return n <= m * (1 + aperture(m)) and m <= n * (1 + aperture(n))


def arm(m, n):
    lo, hi = sorted((m, n))
    return lo == hi or (lo in (4, 16, 64) and hi <= 2 * lo)


def slab(n, w, a, b):
    return abs(a) <= n and n < abs(b) <= n + w


def box(m, n, a, b):
    return int(abs(a) <= m and abs(b) <= n)


def mixed(a, b, c, d, p, q):
    return box(b, d, p, q) - box(a, d, p, q) - box(b, c, p, q) + box(a, c, p, q)


def triangle(q, a):
    return F(max(0, q - abs(a)), q)


def flat(q, a):
    return 2 * triangle(q, a) - triangle(q // 2, a)


def folded(counts):
    h = len(counts) // 2
    return tuple(counts[i] - counts[i + h] for i in range(h))


def chirp(q, a, b):
    terms = [0] * q
    for r in range(q):
        for s in range(q):
            terms[(r * s - a * r - b * s) % q] += 1
    return folded(terms)


def single(q, a, b):
    terms = [0] * q
    terms[(-a * b) % q] = q
    return folded(terms)


def centers(h, q):
    return [h + q + 3 * j * q for j in range(3)]


def cuts(t, a, b):
    return (t - 1, t + a - 1, t - 1, t + b - 1)


def phase(c, s, x, y):
    first = x
    second = c * x - s * y
    third = -(2 * c * s * x + (c * c - s * s) * y)
    return first, second, third


def rational_circle(k):
    return F(1 - k * k, 1 + k * k), F(2 * k, 1 + k * k)


def patch(x, y):
    return F(1, 4) <= x <= F(1, 2) and F(1, 8) <= y <= F(1, 4)


def geom():
    need(aperture(16) == 1 and aperture(17) == F(1, 34))
    count = 0
    for m in range(1, 130):
        for n in range(1, 130):
            hit = region(m, n)
            need(hit == arm(m, n))
            count += int(hit)
    need(count == 129 + 2 * (4 + 16 + 64))
    for n in (3, 5, 8):
        for w in (1, 3, 7):
            for l in range(n, n + w + 1):
                for a in range(-n - 1, n + 2):
                    for b in range(-n - w - 1, n + w + 2):
                        diff = box(n, l, a, b) - box(n, n, a, b)
                        need(diff == int(slab(n, w, a, b) and abs(b) <= l))
    for r in range(1, 130):
        need(sum(int(n < r <= 2 * n) for n in (4, 16, 64)) <= 1)
    for w in range(1, 17):
        for n in (2 * w + 1, 3 * w + 2):
            for a in range(n - w, n + 1):
                for b in range(n - w, n + 1):
                    need(abs(a - b) <= min(a, b) * F(2 * w, n))


def grid():
    for q in (4, 8, 16):
        for a in range(-q - 1, q + 2):
            expected = F(max(0, min(q, 2 * (q - abs(a)))), q)
            need(flat(q, a) == expected)
            need(triangle(q, a) == F(sum(i - j == a for i in range(q) for j in range(q)), q))
        for a in range(-q, q + 1):
            for b in range(-q, q + 1):
                need(chirp(q, a, b) == single(q, a, b))
        for k in (q, q // 2):
            need(sum(triangle(k, u * q) for u in range(-3, 4)) == 1)
    # Check the exponents in the two endpoint terms of the geometric series, as rational identities.
    for q in (16, 24, 32):
        for i in range(0, 4):
            x = F(1, 4) + F(i, 24)
            for j in range(0, 4):
                y = F(1, 8) + F(j, 48)
                a, b = int(q * y), int(q * x)
                beta, alpha = q * y - a, q * x - b
                for r in range(1, a + 1):
                    base = (a - r) * x
                    den = (r + beta) * F(1, q)
                    need(base == q * x * y - (r + beta) * x)
                    need(den == y - F(a - r, q))
                    need(base + b * den == q * x * y - alpha * den)
                    need(0 < den <= F(1, 4) and flat(q, a - r) == flat(q, b - 1) == 1)


def masks():
    for h, q in [(8, 4), (77, 8)]:
        loc = centers(h, q)
        need(loc == [h + q, h + 4 * q, h + 7 * q])
        for j, t in enumerate(loc):
            for a, b in [(1, 2), (2, 1), (2, q // 2)]:
                abcd = cuts(t, a, b)
                need(all(h <= v <= h + 8 * q for v in abcd))
                for i, u in enumerate(loc):
                    for v in range(-q + 1, q):
                        for w in range(-q + 1, q):
                            want = int(i == j and 0 <= v < a and 0 <= w < b)
                            for sign in (-1, 1):
                                need(mixed(*abcd, sign * (u + v), sign * (u + w)) == want)


def real_checks():
    for v in range(-9, 10):
        c, s = rational_circle(v)
        need(c * c + s * s == 1)
        for w in range(-7, 8):
            x, y = rational_circle(w)
            h0, h1, h2 = phase(c, s, x, y)
            need(h0 == x)
            need(h1 == c * x - s * y)
            need(h2 == -s * (c * x - s * y) - c * (s * x + c * y))
            need(8 * max(h0 * h0, h1 * h1, h2 * h2) >= x * x + y * y)
    need(patch(F(1, 4), F(1, 8)) and patch(F(1, 2), F(1, 4)))
    need(not patch(F(1, 2), F(1, 2)) and not patch(F(1, 8), F(1, 8)))
    for i in range(16):
        for j in range(32):
            x, y = F(2 * i + 1, 32), F(2 * j + 1, 64)
            visits = sum(patch((x - F(k, 4)) % 1, (y - F(l, 8)) % 1) for k in range(4) for l in range(8))
            need(visits == 1)


def core():
    geom()
    grid()
    masks()
    real_checks()


# Each row replaces exactly one executable source line in a private child copy.
# Old/new snippets here are not candidates for edits; the search stops before this table.
CHANGES = (
    ("if n in (4, 16, 64):", "if n in (4, 15, 64):"),
    ("return F(1, 2 * n)", "return F(1, n)"),
    ("return F(1)", "return F(2)"),
    ("return n <= m *", "return n < m *"),
    ("and m <= n *", "and m < n *"),
    ("return lo == hi or", "return lo == hi and"),
    ("hi <= 2 * lo", "hi < 2 * lo"),
    ("abs(a) <= n and n <", "abs(a) < n and n <"),
    ("and n < abs(b)", "and n <= abs(b)"),
    ("abs(b) <= n + w", "abs(b) < n + w"),
    ("int(abs(a) <= m", "int(abs(a) < m"),
    ("and abs(b) <= n)", "and abs(b) < n)"),
    ("- box(a, d, p, q)", "+ box(a, d, p, q)"),
    ("- box(b, c, p, q)", "+ box(b, c, p, q)"),
    ("+ box(a, c, p, q)", "- box(a, c, p, q)"),
    ("max(0, q - abs(a))", "max(0, q - a)"),
    ("return 2 * triangle", "return 3 * triangle"),
    ("- triangle(q // 2, a)", "+ triangle(q // 2, a)"),
    ("counts[i] - counts[i + h]", "counts[i] + counts[i + h]"),
    ("r * s - a * r", "r * s + a * r"),
    ("- b * s) % q", "+ b * s) % q"),
    ("terms[(-a * b) % q]", "terms[(a * b) % q]"),
    ("h + q + 3 * j * q", "h + q + 2 * j * q"),
    ("(t - 1, t + a - 1", "(t, t + a - 1"),
    ("t + a - 1, t - 1", "t + a, t - 1"),
    ("t - 1, t + b - 1)", "t, t + b - 1)"),
    ("t + b - 1)", "t + b)"),
    ("first = x", "first = y"),
    ("second = c * x - s * y", "second = c * x + s * y"),
    ("third = -(2 * c * s * x", "third = -(-2 * c * s * x"),
    ("(c * c - s * s) * y)", "(c * c + s * s) * y)"),
    ("F(2 * k, 1 + k * k)", "F(k, 1 + k * k)"),
    ("return F(1, 4) <= x", "return F(1, 4) < x"),
    ("and F(1, 8) <= y", "and F(1, 8) < y"),
)


def mutation_run():
    own = Path(__file__).read_bytes()
    need(own.isascii() and b"\r" not in own and max(map(len, own.splitlines())) <= 115)
    need(not own.startswith(b"#!") and own.endswith(b"\n"))
    tree = ast.parse(own)
    need(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)))
    scalar = (int, str, bytes, bool, type(None))
    need(all(type(n.value) in scalar for n in ast.walk(tree) if isinstance(n, ast.Constant)))
    head, tail = own.split(b"\nCHANGES = (", 1)
    hashes = set()
    with tempfile.TemporaryDirectory() as temp:
        opts = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
        for number, (old, new) in enumerate(CHANGES):
            lines = head.split(b"\n")
            found = [i for i, row in enumerate(lines) if old.encode() in row]
            need(len(found) == 1)
            i = found[0]
            lines[i] = lines[i].replace(old.encode(), new.encode())
            variant = b"\n".join(lines) + b"\nCHANGES = (" + tail
            need(variant not in hashes)
            hashes.add(variant)
            path = Path(temp, "changed_" + str(number) + ".py")
            path.write_bytes(variant)
            proc = subprocess.run([sys.executable] + opts + [str(path), "--core"], capture_output=True)
            need(proc.returncode == 1 and proc.stderr == b"" and proc.stdout == b"FAIL\n")
    need(len(hashes) >= 25)
    return len(hashes)


def main():
    core()
    if sys.argv[1:] == ["--core"]:
        return
    need(not sys.argv[1:])
    killed = mutation_run()
    print("PASS cone/arms, strip masks, flat interpolation, exact chirp, real phases and patch cover")
    print("Physical one-line variants rejected:", killed)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    try:
        main()
    except Exception:
        print("FAIL")
        sys.exit(1)
