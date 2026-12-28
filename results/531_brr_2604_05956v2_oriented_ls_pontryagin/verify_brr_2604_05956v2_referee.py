"""Independent exact audit. See accompanying report for proofs and usage."""

import sys
from functools import lru_cache
from itertools import combinations
from math import comb

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(condition, key):
    if not condition:
        print("FAIL " + key)
        raise SystemExit(3)


@lru_cache(None)
def width(n, k):
    return comb(n, k) if 0 <= k <= n else 0


@lru_cache(256)
def low(w):
    return (1 << w) - 1


def unpack(v, w):
    return v & low(w), v >> w


def join(a, b, w):
    return a | (b << w)


def norow(r, x, piv, occupied):
    while r & occupied:
        j = (r & occupied).bit_length() - 1
        u, v = piv[j]
        r ^= u
        x ^= v
    return r, x


def tail_solve(n, k, b):
    # Omitted first variable: two independent tail multiplications.
    b0, b1 = unpack(b, width(n - 1, k + 1))
    r0, e0 = solve(n - 1, k, b0)
    r1, e1 = solve(n - 1, k - 1, b1)
    return join(r0, r1, width(n - 1, k + 1)), join(e0, e1, width(n - 1, k))


@lru_cache(32768)
def solve(n, k, b):
    # (quotient coordinates, linear lift) for L: A_n^k -> A_n^(k+1).
    if not b or not width(n, k):
        return b, 0
    if n in (8, 12) and b & (b - 1):
        a = c = 0
        for j, byte in enumerate(b.to_bytes((b.bit_length() + 7) // 8, "little")):
            if byte:
                u, v = byte_map(n, k, j, byte)
                a ^= u
                c ^= v
        return a, c
    if n == 1:
        return (0, b) if k == 0 else (b, 0)
    b0, b1 = unpack(b, width(n - 1, k + 1))
    a, c = solve(n - 1, k, b0)
    r, e = tail_solve(n - 1, k - 1, b1 ^ c)
    x = join(c, e, width(n - 1, k))
    _, piv, occupied = state(n, k)
    r, x = norow(r, x, piv, occupied)
    return join(a, r, width(n - 1, k + 1)), x


@lru_cache(131072)
def byte_map(n, k, j, byte):
    w = byte & -byte
    a, c = solve(n, k, w << (8 * j))
    if w != byte:
        r, e = byte_map(n, k, j, byte ^ w)
        a ^= r
        c ^= e
    return a, c


@lru_cache(None)
def state(n, k):
    # Kernel, echelon table of the cross block, mask of its pivots.
    if not width(n, k):
        return (), {}, 0
    if k == n:
        return (1,), {}, 0
    if k == 0:
        return (), {}, 0
    w = width(n - 1, k)
    z = width(n - 2, k - 1)
    basis = [a << w for a in state(n - 2, k - 1)[0]]
    basis.extend(a << (w + z) for a in state(n - 2, k - 2)[0])
    piv = {}
    occupied = 0
    for c in state(n - 1, k)[0]:
        r, e = tail_solve(n - 1, k - 1, c)
        r, x = norow(r, join(c, e, w), piv, occupied)
        if r:
            j = r.bit_length() - 1
            piv[j] = (r, x)
            occupied |= 1 << j
        else:
            basis.append(x)
    return tuple(basis), piv, occupied


@lru_cache(None)
def probe(n, k, carry):
    # For each k-support compute top coefficient after adding zero/two tokens per site.
    if not width(n, k) or carry > n - k:
        return 0
    if not n:
        return int(carry == 0)
    out = []
    for fixed in (0, 1):
        v = 0
        for extra in (0, 2):
            rem = carry + fixed + extra - 1
            if rem >= 0:
                v ^= probe(n - 1, k - fixed, rem)
        out.append(v)
    return join(out[0], out[1], width(n - 1, k))


def critical(n, i):
    m = n - 1
    k = m - 4 * i
    basis = state(m, k)[0]
    f = probe(m, k, 0)
    hits = sum(bin(f & v).count("1") % 2 for v in basis)
    return len(basis), hits


def put(mask, j, n):
    while j < n and mask & (1 << j):
        j += 1
    return mask | (1 << j) if j < n else -1


def toggle(s, a):
    if a >= 0:
        s.symmetric_difference_update((a,))


def masks(n, k):
    if k < 0:
        return []
    return [sum(1 << j for j in v) for v in combinations(range(n), k)]


def times_l(s, n):
    out = set()
    for a in s:
        for j in range(n):
            toggle(out, put(a, j, n))
    return out


def ep(n, j):
    out = set()
    for v in combinations(range(n), j):
        a = 0
        for p in v + v:
            a = put(a, p, n)
            if a < 0:
                break
        toggle(out, a)
    return out


def catmask(a):
    for run in bin(a)[2:].split("0"):
        if run:
            n = len(run)
            z = n // 2 + 1
            if n % 2 or z & (z - 1):
                return False
    return True


def odd(x):
    return bin(x).count("1") & 1


def rows(n, d):
    keys = masks(n, d)
    ind = {a: 1 << j for j, a in enumerate(keys)}
    cols = [sum(ind[x] for x in times_l({a}, n)) for a in masks(n, d - 1)]
    red = {}
    for col in cols:
        while col and col.bit_length() in red:
            col ^= red[col.bit_length()]
        if col:
            red[col.bit_length()] = col
    return ind, cols, red


def residue(v, red):
    for j in sorted(red, reverse=True):
        if v & (1 << (j - 1)):
            v ^= red[j]
    return v


def small():
    for n in range(9):
        dims = []
        for d in range(n + 1):
            ind, cols, red = rows(n, d)
            h = len(ind) - len(red)
            dims.append(h)
            kk = len(state(n, n - d)[0])
            check(h == kk, "dual dimensions")
            if len(ind) <= 10:
                fs = [u for u in range(1 << len(ind)) if all(not odd(u & c) for c in cols)]
                check(len(fs) == 1 << h, "character dual")
            if d % 2 == 0:
                e = ep(n, d // 2)
                check(e == {x for x in ind if catmask(x)}, "Dyck parity")
                v = sum(ind[x] for x in e)
                survive = bool(residue(v, red))
                probevec = probe(n, n - d, 0)
                hit = any(odd(probevec & a) for a in state(n, n - d)[0])
                check(survive == hit, "paired class")
                if len(ind) <= 10:
                    total = sum((-1) ** odd(u & v) for u in fs)
                    check(total == (0 if survive else len(fs)), "Fourier")
        ext = dims + [0]
        for d in range(n + 2):
            check(ext[d] - ext[n + 1 - d] == width(n, d) - width(n, d - 1), "Hilbert reciprocity")
    d, _, p = rows(3, 2)
    check(residue(d[3], p) == 0 and len(p) == 3, "BRR n=4 relation")
    seed = {15, 23, 27, 29, 30, 57, 58, 71, 75, 77, 78, 105, 106, 113, 114}
    hits = [len(times_l({a}, 7) & seed) for a in masks(7, 3)]
    check(hits == list(map(int, "22202200020220222022022022020002022")), "all seed columns")
    check(not any(k % 2 for k in hits), "seed null")
    check(ep(7, 2) == {27, 51, 54, 99, 102, 108}, "seed square")
    check(seed.intersection(ep(7, 2)) == {27}, "seed odd")


@lru_cache(None)
def lambda_block(n, j, power, mask):
    v = ep(n, j)
    for _ in range(power):
        v = times_l(v, n)
    return int(mask in v)


@lru_cache(None)
def topchain(blocks, j):
    # [top] L^(sum(blocks)-2j) e_j^2, evaluated by Kunneth and the binomial theorem.
    u = sum(blocks) - 2 * j
    if j < 0 or u < 0:
        return 0
    if not blocks:
        return int(j == 0)
    m = blocks[0]
    ans = 0
    for v in range(min(j, m // 2) + 1):
        p = m - 2 * v
        if p <= u and comb(u, p) % 2:
            a = lambda_block(m, v, p, (1 << m) - 1)
            ans ^= a & topchain(blocks[1:], j - v)
    return ans


def buffer(h):
    n = (1 << h) + h - 2
    offset = 0
    mask = 0
    for b in range(h):
        size = 1 << b
        mask |= ((1 << size) - 1) << offset
        offset += size + 1
    return n, mask


def detectors(heavy):
    for h in range(2, 5 if heavy else 4):
        q = 1 << h
        m, mask = buffer(h)
        check(mask.bit_length() == m and odd(mask) == 1, "buffer length")
        check(lambda_block(m, 0, q - 1, mask) == 1, "buffer unit")
    for i in range(1, 13):
        h = 2 * i
        # Only j=0,1 survive the four-variable buffer projection.
        two = (2,) * h
        a = topchain(two, h) * lambda_block(4, 0, 3, 11)
        b = topchain(two, h - 1) * lambda_block(4, 1, 1, 11)
        check(a ^ b == 1 and 2 * h + 4 + h + 1 == 6 * i + 5, "two-block detector")
        check(7 * i + (i - 1) + 1 == 8 * i, "seed dimensions")
    for rs in ((1,), (3,), (3, 1), (3, 3), (7,), (7, 3, 1)):
        if not heavy and max(rs) > 3:
            continue
        i = sum(rs)
        h = (2 * max(rs)).bit_length()
        q = 1 << h
        p, witness = buffer(h)
        both = tuple(2 * r for r in rs) * 2
        check(topchain(both, 2 * i) == 1, "symmetric top")
        val = 0
        for j in range(q // 2):
            v = lambda_block(p, j, q - 1 - 2 * j, witness)
            u = topchain(both, 2 * i - j)
            check(not j or not u, "positive swap terms")
            val ^= v & u
        check(val == 1, "swap detector")
        check(sum(both) + len(both) + p + 1 == 4 * i + 2 * len(rs) + q + h - 1, "swap dimension")
    for i, c, n in [(4, (6,), 27), (5, (6, 2), 33)]:
        r = c * 2
        p = (6, 5)
        summed = 0
        for j in range(2, 6):
            u = topchain(r, 2 * i - j)
            v = topchain(p, j)
            check(not u or j == 2, "shifted swap")
            summed ^= u & v
        check(summed == 1 and sum(r + p) + len(r + p) == n, "shifted detection")
    check([topchain((6,), j) for j in range(4)] == [1, 1, 1, 1], "six profile")
    check([topchain((5,), j) for j in range(3)] == [0, 0, 1], "five profile")


def quick(heavy):
    small()
    detectors(heavy)
    check(critical(7, 1) == (0, 0) and critical(8, 1) == (2, 1), "boundary p1")


def full():
    quick(True)
    for n, i, dim, nonzero in ((15, 2, 4, 0), (16, 2, 202, 1), (22, 3, 1228, 0),
                               (25, 4, 0, 0), (26, 4, 34, 0), (29, 5, 0, 0)):
        got, hits = critical(n, i)
        check(got == dim and bool(hits) == bool(nonzero), "critical " + str(n))
        print("n=%d i=%d quotient=%d odd_pairings=%d" % (n, i, got, hits), flush=True)
    print("Block witnesses: n=8,16,23,27,33; thresholds 8,16,23,27; 30<=n0(5)<=33.")
    print("PASS")


# Physical single-site mathematical countermodels. Parse only the implementation above this boundary.
MUTATIONS = (
    ("return int(carry == 0)", "return 0"),
    ("for extra in (0, 2):", "for extra in (0, 1):"),
    ("if rem >= 0:", "if rem > 0:"),
    ("carry + fixed + extra - 1", "carry + fixed + extra - 2"),
    ("not width(n, k) or carry > n - k", "not width(n, k) or carry >= n - k"),
    ("return (1,), {}, 0", "return (), {}, 0"),
    ("basis.append(x)", "basis.append(0)"),
    ("return comb(n, k) if 0 <= k <= n else 0", "return comb(n, k) if 0 < k <= n else 0"),
    ("v + v:", "v:"),
    ("j += 1", "j += 2"),
    ("return mask | (1 << j) if j < n else -1", "return mask | (1 << j) if j + 1 < n else -1"),
    ("s.symmetric_difference_update((a,))", "s.add(a)"),
    ("if a >= 0:", "if a > 0:"),
    ("for j in range(n):", "for j in range(1, n):"),
    ("bin(a)[2:].split(\"0\")", "bin(a)[2:].split(\"1\")"),
    ("n // 2 + 1", "n // 2"),
    ("z & (z - 1)", "z & (z + 1)"),
    ("return bin(x).count(\"1\") & 1", "return 0"),
    ("red[col.bit_length()] = col", "red[col.bit_length()] = 0"),
    ("v ^= red[j]", "v |= red[j]"),
    ("v = ep(n, j)", "v = ep(n, j + 1)"),
    ("for _ in range(power):", "for _ in range(max(0, power - 1)):"),
    ("return int(mask in v)", "return int(mask not in v)"),
    ("u = sum(blocks) - 2 * j", "u = sum(blocks) - j"),
    ("return int(j == 0)", "return 0"),
    ("p = m - 2 * v", "p = m - v"),
    ("if p <= u and comb(u, p) % 2:", "if p <= u:"),
    ("topchain(blocks[1:], j - v)", "topchain(blocks[1:], j)"),
    ("offset += size + 1", "offset += size"),
    ("n = (1 << h) + h - 2", "n = (1 << h) + h - 1"),
    ("k = m - 4 * i", "k = m - 3 * i"),
    ("b1 ^ c)", "b1)"),
    ("x ^= v", "x |= v"),
    ("r, join(c, e, w), piv, occupied", "r, join(c, 0, w), piv, occupied"),
)


def mutation_test():
    from pathlib import Path
    import subprocess
    import tempfile
    source = Path(__file__).read_bytes()
    check(b"\r" not in source and source.isascii(), "source format")
    check(max(map(len, source.splitlines())) <= 115, "width")
    code, suffix = source.decode("ascii").split("# Physical single-site", 1)
    done = 0
    with tempfile.TemporaryDirectory() as td:
        for number, (old, new) in enumerate(MUTATIONS, 1):
            check(code.count(old) == 1, "mutation site " + str(number))
            path = Path(td, "mutant_%02d.py" % number)
            altered = code.replace(old, new) + "# Physical single-site" + suffix
            path.write_bytes(altered.encode("ascii"))
            results = []
            for flags in ([], ["-O"]):
                p = subprocess.run([sys.executable, "-B", "-S"] + flags + [str(path), "--quick"],
                                   capture_output=True, timeout=60)
                results.append((p.returncode, p.stdout, p.stderr))
            check(results[0] == results[1], "mutant modes " + str(number))
            rc, out, err = results[0]
            check(rc == 3 and out.startswith(b"FAIL ") and not err, "surviving mutant " + str(number))
            done += 1
    print("Physical single-line mutants killed in both modes:", done)


if __name__ == "__main__":
    if sys.argv[1:] == ["--quick"]:
        quick(False)
        print("PASS quick")
    elif sys.argv[1:] == ["--mutations"]:
        mutation_test()
    elif len(sys.argv) == 1:
        full()
    else:
        raise SystemExit(2)
