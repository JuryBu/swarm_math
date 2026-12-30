"""Finite checks of Boolean refinements and degree-one polynomial-ring tests."""
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Disagreement(Exception):
    pass


def check(b, label):
    if not b:
        raise Disagreement(label)


def vectors(d):
    return range(1 << d)


def apply(cols, v):
    y = 0
    for i, c in enumerate(cols):
        if v & (1 << i):
            y ^= c
    return y


def columns(n, code):
    mask = (1 << n) - 1
    return tuple((code >> (j * n)) & mask for j in range(n))


def trans(cols, n):
    return tuple(sum(((c >> i) & 1) << j for j, c in enumerate(cols)) for i in range(n))


def rank(cols):
    basis = {}
    for c in cols:
        while c:
            j = c.bit_length() - 1
            if j not in basis:
                basis[j] = c
                break
            c ^= basis[j]
    return len(basis)


def null_dim(cols):
    return len(cols) - rank(cols)


def copies(cols, n, m):
    return tuple(c << (n * j) for j in range(m) for c in cols)


def refine(a, w):
    return sum(3 << (2 * i) for i in range(w) if a & (1 << i))


def partition():
    total = 0
    for w in (1, 2, 4, 8):
        for a in vectors(w):
            h = refine(a, w)
            bits = [(a >> i) & 1 for i in range(w)]
            lo = sum(x << (2 * i) for i, x in enumerate(bits))
            hi = sum(x << (2 * i + 1) for i, x in enumerate(bits))
            check(h == (hi | lo) and not (hi & lo), "children")
            check(bool(a) == bool(lo) == bool(hi), "proper split")
            check(a == sum(((h >> (2 * j)) & 1) << j for j in range(w)), "retraction")
            for b in range(min(1 << w, 16)):
                check(refine(a ^ b, w) == (h ^ refine(b, w)), "addition")
                check(refine(a & b, w) == (h & refine(b, w)), "multiplication")
            total += 1
    check(total == 278, "Boolean samples")
    return total


def one_fibre():
    samples = 0
    for n in (1, 2, 3):
        for code in range(1 << (n * n)):
            cols = columns(n, code)
            rows = trans(cols, n)
            ker = [v for v in vectors(n) if apply(cols, v) == 0]
            image = {apply(cols, v) for v in vectors(n)}
            coimage = {apply(rows, v) for v in vectors(n)}
            check(1 << rank(cols) == len(image), "image basis")
            check(1 << null_dim(cols) == len(ker), "annihilator")
            check(len(coimage) * len(ker) == 1 << n, "dual cokernel")
            check(trans(rows, n) == cols, "adjoint twice")
            for i in range(n):
                check(apply(cols, 1 << i) == ((code >> (n * i)) % (1 << n)), "column interpretation")
                for j in range(n):
                    check(((rows[j] >> i) & 1) == ((cols[i] >> j) & 1), "dual functional")
            for m in (0, 1, 2, 3):
                tor_matrix = copies(cols, n, m)
                tor = null_dim(tor_matrix)
                ext_matrix = copies(rows, n, m)
                ext = n * m - rank(ext_matrix)
                check((1 << tor) == len(ker) ** m, "flat two-term resolution")
                check((1 << ext) * len(coimage) ** m == 1 << (n * m), "coinduced resolution")
                check(ext == tor, "dimension duality")
                if m:
                    for j in range(m):
                        check(tor_matrix[n * j] == (cols[0] << (n * j)), "tensor copy")
            samples += 1
    check(samples == 530, "matrix range")
    return samples


def fused():
    pairs = 0
    n = 2
    for a in vectors(4):
        for b in vectors(4):
            ca, cb = columns(n, a), columns(n, b)
            for m, r in ((1, 0), (0, 1), (2, 1), (1, 2)):
                left = copies(ca, n, m)
                right = copies(cb, n, r)
                full = left + tuple(c << (m * n) for c in right)
                lim = len(full)
                k = null_dim(full)
                single_a = sum(apply(ca, x) == 0 for x in vectors(n))
                single_b = sum(apply(cb, x) == 0 for x in vectors(n))
                check(1 << k == single_a ** m * single_b ** r, "two idempotents")
                check(null_dim(trans(full, lim)) == k, "global Ext")
                check((k == 0) == ((not m or single_a == 1) and (not r or single_b == 1)), "residue tests")
                if m and r:
                    check((k == 0) == (rank(ca) == n and rank(cb) == n), "joint detection")
                pairs += 1
    check(pairs == 1024, "product samples")
    return pairs


def shift_checks():
    samples = 0
    for n in range(1, 8):
        # Projection from n+1 coefficients to n models the coinduced shift.
        shift = tuple((1 << i) >> 1 for i in range(n + 1))
        check(rank(shift) == n and null_dim(shift) == 1, "surjection")
        monomial = tuple(1 << (i + 1) for i in range(n))
        check(rank(monomial) == n, "regular element")
        check(trans(monomial, n + 1) == shift, "dual shift")
        for v in vectors(n):
            lift = v << 1
            check(apply(shift, lift) == v, "right inverse")
            check(apply(monomial, v) == lift, "polynomial shift")
            check(apply(shift, lift ^ 1) == v, "constant summand")
            samples += 1
    check(samples == 254, "coefficient samples")
    return samples


def run():
    return (partition(), one_fibre(), fused(), shift_checks())


def changes():
    return [
        ("range(1 << d)", "range(1 << max(d - 1, 0))"),
        ("y ^= c", "y |= c"),
        ("if v & (1 << i):", "if v & (2 << i):"),
        ("mask = (1 << n) - 1", "mask = (1 << n) - 2"),
        ("(code >> (j * n)) & mask", "(code >> j) & mask"),
        ("((c >> i) & 1) << j", "((c >> i) & 1) << i"),
        ("c ^= basis[j]", "c = 0"),
        ("return len(basis)", "return min(1, len(basis))"),
        ("return len(cols) - rank(cols)", "return max(0, len(cols) - 1 - rank(cols))"),
        ("c << (n * j) for j in range(m)", "c << j for j in range(m)"),
        ("3 << (2 * i)", "2 << (2 * i)"),
        ("x << (2 * i) for i,", "x << i for i,"),
        ("x << (2 * i + 1)", "x << (2 * i)"),
        ("refine(a ^ b, w) ==", "refine(a | b, w) =="),
        ("refine(a & b, w) ==", "refine(a ^ b, w) =="),
        ("apply(cols, v) == 0]", "apply(cols, v) == 1]"),
        ("coimage = {apply(rows, v)", "coimage = {apply(tuple(0 for _ in rows), v)"),
        ("tor = null_dim(tor_matrix)", "tor = rank(tor_matrix)"),
        ("ext = n * m - rank(ext_matrix)", "ext = rank(ext_matrix)"),
        ("full = left + tuple(c << (m * n)", "full = left + tuple(c << m"),
        ("single_a = sum(apply(ca, x)", "single_a = sum(apply(cb, x)"),
        ("single_b = sum(apply(cb, x)", "single_b = sum(apply(ca, x)"),
        ("(rank(ca) == n and rank(cb) == n)", "(rank(ca) == n or rank(cb) == n)"),
        ("(1 << i) >> 1 for i in range(n + 1)", "(1 << i) >> 2 for i in range(n + 1)"),
        ("1 << (i + 1) for i in range(n)", "1 << i for i in range(n)"),
        ("lift = v << 1", "lift = v << 2"),
        ("shift, lift ^ 1", "shift, lift ^ 2"),
        ("null_dim(shift) == 1", "null_dim(shift) == 0"),
    ]


def mutate():
    source = Path(__file__).read_bytes()
    body, sep, tail = source.partition(b"def changes():")
    flags = ["-B"] * sys.flags.dont_write_bytecode + ["-S"] * sys.flags.no_site + ["-O"] * sys.flags.optimize
    mode = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    env = dict(os.environ, EXPECTED_MODE=str(tuple(map(int, mode))))
    receipts = []
    with tempfile.TemporaryDirectory() as tmp:
        for i, (a, b) in enumerate(changes(), 1):
            old, new = a.encode("ascii"), b.encode("ascii")
            if body.count(old) != 1:
                raise RuntimeError(("edit not unique", i))
            changed = body.replace(old, new) + sep + tail
            check(sum(u != v for u, v in zip(source.splitlines(), changed.splitlines())) == 1, "one line")
            path = Path(tmp, "case_%02d.py" % i)
            path.write_bytes(changed)
            p = subprocess.run([sys.executable, *flags, str(path), "--child"], env=env, capture_output=True)
            if p.returncode != 17 or p.stderr or not p.stdout.startswith(b"Disagreement:"):
                raise RuntimeError(("survivor or invalid child", i, p.returncode, p.stdout[:60], p.stderr[:200]))
            receipts.append(p.stdout.strip())
    print("physical mathematical mutations: %d/%d" % (len(receipts), len(changes())))
    print("rejection-label digest:", hashlib.sha256(b"\n".join(receipts)).hexdigest())


if __name__ == "__main__":
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif sys.argv[1:] in ([], ["--child"]):
        if sys.argv[1:] == ["--child"]:
            actual = (int(sys.flags.dont_write_bytecode), int(sys.flags.no_site), sys.flags.optimize)
            if os.environ.get("EXPECTED_MODE") != str(actual):
                raise RuntimeError("mode mismatch")
        try:
            print("Boolean supports, fibre operators, product modules, shift lifts:", *run())
        except Disagreement as exc:
            print("Disagreement:", exc)
            sys.exit(17)
    else:
        sys.exit(2)
