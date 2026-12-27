import functools
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile


for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class MathError(Exception):
    pass


def check(ok, label):
    if not ok:
        raise MathError(label)


def digits(p, m, a):
    out = []
    for _ in range(m):
        out.append(a % p)
        a //= p
    return out


def pack(p, row):
    value = 0
    for t in reversed(row):
        value = value * p + t
    return value


def times(p, m, a, b):
    x, y = digits(p, m, a), digits(p, m, b)
    out = [sum(x[i] * y[j-i] for i in range(j+1)) % p for j in range(m)]
    return pack(p, out)


def difference(p, m, a, b):
    x, y = digits(p, m, a), digits(p, m, b)
    return pack(p, [(u-v) % p for u, v in zip(x, y)])


def weight(p, a):
    n = 0
    while a:
        n += 1
        a //= p
    return n


def prefix(p, m, a, b):
    if a == b:
        return m
    if p == 2:
        return m - (a ^ b).bit_length()
    for j in range(m):
        if a != b:
            a //= p
            b //= p
        else:
            return m - j
    return 0


@functools.lru_cache(maxsize=None)
def tables(p, m):
    size = p ** m
    images = [[times(p, m, a, c) for c in range(size)] for a in range(size)]
    lcp = [[prefix(p, m, a, b) for b in range(size)] for a in range(size)]
    fees = [weight(p, c) for c in range(size)]
    return size, images, lcp, fees


def scores(p, m, a, b, u, v):
    size, images, lcp, fee = tables(p, m)
    return [lcp[u][images[a][c]] + lcp[v][images[b][c]] - fee[c] for c in range(size)]


def exact(p, m, a, b):
    size = p ** m
    return min((max(scores(p, m, a, b, u, v)), u, v)
               for u in range(size) for v in range(size))


def quotient(p, m, a, b):
    size = p ** m
    h = [weight(p, c) for c in range(size)]
    im = [times(p, m, a, c) for c in range(size)]
    jm = [times(p, m, b, c) for c in range(size)]
    dist = [[h[difference(p, m, u, v)] for v in range(size)] for u in range(size)]
    radius = max(min(h[c] + dist[u][im[c]] + dist[v][jm[c]] for c in range(size))
                 for u in range(size) for v in range(size))
    return 2*m - radius


@functools.lru_cache(maxsize=None)
def masks(p, m):
    size = p ** m
    ans = []
    for b in range(size):
        row = []
        for j in range(m+1):
            step = p ** (m-j)
            start = b - b % step
            row.append(((1 << step) - 1) << start)
        ans.append(row)
    return ans


@functools.lru_cache(maxsize=512)
def cover_plan(p, m, a, k):
    size, images, lcp, fee = tables(p, m)
    out = []
    for u in range(size):
        pairs = []
        for c in range(size):
            need = fee[c] + k - lcp[u][images[a][c]]
            if need <= 0:
                break
            if need <= m:
                pairs.append((c, need))
        else:
            out.append(pairs)
    return tuple(sorted(out, key=len))


def covers(p, m, a, b, k):
    size, im, _, _ = tables(p, m)
    full = (1 << size) - 1
    balls = masks(p, m)
    br = [balls[z] for z in im[b]]
    for pairs in cover_plan(p, m, a, k):
        covered = 0
        for c, need in pairs:
            covered |= br[c][need]
        if covered != full:
            return False
    return True


def count_threshold(p, m, k):
    size = p ** m
    return sum((1 if a == b else 2) for a in range(size) for b in range(a, size)
               if covers(p, m, a, b, k))


def rank(p, rows):
    if not rows:
        return 0
    a = [row[:] for row in rows]
    r = 0
    for j in range(len(a[0])):
        v = next((i for i in range(r, len(a)) if a[i][j] % p), None)
        if v is None:
            continue
        a[r], a[v] = a[v], a[r]
        inv = pow(a[r][j], p-2, p)
        a[r] = [(t*inv) % p for t in a[r]]
        for i in range(r+1, len(a)):
            f = a[i][j]
            a[i] = [(u-f*t) % p for u, t in zip(a[i], a[r])]
        r += 1
    return r


def hankel(p, m, qnum, target, length, n):
    coeff = list(reversed(digits(p, m, qnum))) + [0] * (n+1)
    rhs = list(reversed(digits(p, m, target)))
    return [coeff[h:h+n+1] + [rhs[h]] for h in range(length)]


def inconsistent(p, m, a, b, k, u, v):
    cases = []
    for n in range(m):
        total = n + k + 2
        for r in range(m+1):
            s = total - r
            if not 0 <= s <= m:
                continue
            mat = hankel(p, m, a, u, r, n) + hankel(p, m, b, v, s, n)
            lo = rank(p, [row[:-1] for row in mat])
            hi = rank(p, mat)
            check(hi > lo, "rank obstruction")
            cases.append((n, r, s, lo, hi))
    return cases


def ordered_ball(p, d, r):
    return 1 + sum(math.comb(d, s) * math.comb(t-1, s-1) * (p-1)**s * p**(t-s)
                   for t in range(1, r+1) for s in range(1, min(d, t)+1))


def star(p, d, m):
    return sum((d-1) // p**j for j in range(1, m+1))


def levels(p, m, a, b):
    path = [(i, 0) for i in range(m+1)] + [(m, j) for j in range(1, m+1)]
    seq = []
    for i, j in path:
        ai = (a % p**i) * p**(m-i)
        bj = (b % p**j) * p**(m-j)
        seq.append(exact(p, m, ai, bj)[0])
    return seq


def core():
    for p, d, r in ((2, 3, 3), (3, 2, 2)):
        nball = sum(sum(weight(p, z) for z in zs) <= r for zs in itertools.product(range(p**r), repeat=d))
        check(nball == ordered_ball(p, d, r), "ordered ball")
        check((p-1)*nball <= p**(r+1)*math.comb(r+d-1, d-1), "volume bound")
    check(digits(3, 4, 64) == [1, 0, 1, 2], "digits")
    check(pack(3, [1, 0, 1, 2]) == 64, "pack")
    check(times(3, 3, 5, 7) == 26, "polynomial product")
    check(difference(3, 3, 9, 1) == 11, "digit subtraction")
    check([weight(3, c) for c in (0, 2, 3, 8, 9)] == [0, 1, 2, 2, 3], "degree cost")
    check([prefix(3, 3, 10, c) for c in (10, 9, 12, 0)] == [3, 2, 1, 0], "ternary prefix")
    check([prefix(2, 4, 9, c) for c in (9, 8, 10, 1)] == [4, 3, 2, 0], "binary prefix")
    check(masks(3, 2)[4] == [511, 56, 16], "prefix cylinder")
    check(rank(3, [[2, 1], [1, 2]]) == 1 and rank(3, [[1, 2], [1, 1]]) == 2, "row reduction")
    check(hankel(2, 4, 9, 12, 3, 2) == [[1, 0, 0, 1], [0, 0, 1, 1], [0, 1, 0, 0]], "Hankel")
    check(star(2, 9, 2) == 6 and star(2, 8, 2) == 4 and star(3, 7, 2) == 2, "star formula")
    check(scores(2, 1, 1, 1, 0, 1) == [1, 0], "degree charge")
    check(cover_plan(2, 1, 1, 1) == ([(0, 1), (1, 1)],), "first cover plan")
    examples = [(2, 4, 9, 14, 2), (3, 3, 12, 10, 1), (2, 1, 1, 1, 1)]
    for p, m, a, b, k in examples:
        got, u, v = exact(p, m, a, b)
        check(got == k, "sharp radius")
        check(quotient(p, m, a, b) == k, "quotient radius")
        check(covers(p, m, a, b, k) and not covers(p, m, a, b, k+1), "full cover")
        rows = inconsistent(p, m, a, b, k, u, v)
        check((rows or m == 1) and len({(n, r, s) for n, r, s, _, _ in rows}) == len(rows), "rank range")
    for p, m in ((2, 2), (3, 1)):
        for a, b in itertools.product(range(p**m), repeat=2):
            k = exact(p, m, a, b)[0]
            check(covers(p, m, a, b, k) and not covers(p, m, a, b, k+1), "all small radii")
    seq = levels(2, 4, 9, 14)
    check(len(seq) == 9 and seq[0] == 0 and seq[-1] == 2, "index path")
    check(all(y <= x+1 for x, y in zip(seq, seq[1:])), "index inequality")
    check(count_threshold(2, 2, 1) == 7, "ordered census")
    return seq


def full():
    seq = core()
    print("Index path:", *seq)
    prop = 3 + exact(2, 4, 9, 14)[0]
    small = 3 + exact(2, 1, 1, 1)[0]
    check(2*prop + small == 14, "direct sum")
    print("Explicit binary dimension-nine product: 5+5+4 =", 2*prop + small)
    for p, m, a, b in ((2, 4, 9, 14), (3, 3, 12, 10)):
        k, u, v = exact(p, m, a, b)
        rows = inconsistent(p, m, a, b, k, u, v)
        print("Field, depth, numerators, offset, witness, rank obstructions:", p, m, a, b, k, u, v, len(rows))
    for p, orders, ones, twos in (
        (2, range(1, 8), (1, 7, 41, 185, 849, 3631, 15327), (0, 0, 0, 2, 10, 76, 456)),
        (3, range(1, 5), (0, 0, 32, 696), (0, 0, 0, 0)),
    ):
        for m, one, two in zip(orders, ones, twos):
            counts = [count_threshold(p, m, k) for k in (1, 2, 3)]
            check(counts == [one, two, 0], "threshold census")
            print("Field, depth, pairs, threshold counts 1/2/3:", p, m, p**(2*m), *counts)


def mutation_specs():
    return [
        ("math.comb(t-1, s-1)", "math.comb(t, s-1)"),
        ("out.append(a % p)", "out.append(a // p)"),
        ("value = value * p + t", "value = value + t"),
        ("range(j+1)) % p", "range(j)) % p"),
        ("(u-v) % p", "(u+v) % p"),
        ("n += 1", "n += 2"),
        ("return m\n", "return m-1\n"),
        ("m - (a ^ b).bit_length()", "m + (a ^ b).bit_length()"),
        ("return m - j", "return m - j + 1"),
        (" - fee[c] for", " + fee[c] for"),
        ("return 2*m - radius", "return 2*m + radius"),
        ("step = p ** (m-j)", "step = p ** max(0, m-j-1)"),
        ("start = b - b % step", "start = 0"),
        ("need = fee[c] + k -", "need = fee[c] + k +"),
        ("if need <= 0:", "if need <= 1:"),
        ("if need <= m:", "if need < m:"),
        ("covered |= br[c][need]", "covered &= br[c][need]"),
        ("1 if a == b else 2", "1 if a == b else 1"),
        ("inv = pow(a[r][j], p-2, p)", "inv = 1"),
        ("(u-f*t) % p", "(u+f*t) % p"),
        ("coeff[h:h+n+1]", "coeff[h+1:h+n+2]"),
        (" + [rhs[h]]", " + [0]"),
        ("total = n + k + 2", "total = n + k + 1"),
        ("sum((d-1) //", "sum(d //"),
        ("range(1, m+1)]\n    seq", "range(1, m)]\n    seq"),
        ("(a % p**i)", "(a % 1)"),
    ]


def mutations():
    src = pathlib.Path(__file__).read_text(encoding="ascii")
    cut = src.index("def mutation_specs():")
    with tempfile.TemporaryDirectory() as d:
        for idx, (old, new) in enumerate(mutation_specs(), 1):
            front, back = src[:cut], src[cut:]
            if front.count(old) != 1:
                raise RuntimeError("unresolved mutation site %d" % idx)
            mutated = front.replace(old, new) + back
            path = pathlib.Path(d).joinpath("variant_%02d.py" % idx)
            path.write_bytes(mutated.encode("ascii"))
            if path.read_bytes() == src.encode("ascii"):
                raise RuntimeError("unchanged physical variant")
            for opt in ([], ["-O"]):
                res = subprocess.run([sys.executable, "-B", "-S"] + opt + [str(path), "--core"],
                                     stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
                if res.returncode != 31 or not res.stderr.startswith(b"MATH-FAIL:") or res.stdout:
                    raise RuntimeError("variant %d not mathematically rejected: %r" % (idx, res.stderr))
            print("Physical variant %02d mathematically rejected in both modes." % idx)


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--core"]:
            core()
        elif sys.argv[1:] == ["--mutations"]:
            core()
            mutations()
        elif not sys.argv[1:]:
            full()
        else:
            raise SystemExit("Unsupported option")
    except MathError as exc:
        print("MATH-FAIL:", exc, file=sys.stderr)
        raise SystemExit(31)
