"""Exact referee audit. Run python3.9 -B -S FILE, also with -O. No dependencies."""
import heapq
import itertools
import math
import random
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path


class Mismatch(Exception):
    pass


def must(condition, message):
    if not condition:
        raise Mismatch(message)


def weights(t):
    a, b, c, e, x, y, f, g, z = t
    first = b * c * e
    second = a * c * e
    third = (x * b + y * a) * e
    fourth = f * b * c + g * a * c + z * (x * b + y * a)
    return first, second, third, fourth


def is_type(t):
    a, b, c, e, x, y, f, g, z = t
    w = weights(t)
    if math.gcd(*w) != 1 or len(set(w)) != 4 or sum(d > 0 for d in (f, g, z)) < 2:
        return False
    vals = tuple(k * v for k, v in zip((a, b, c, e), w))
    if len(set(vals)) != (3 if y else 2) or (not y and vals[2] != vals[0]):
        return False
    # Independent critical-exponent test: bounded subset sums of arbitrarily many copies.
    for idx, (v, lim) in enumerate(zip(w, (a, b, c, e))):
        cap = lim * v
        mask = (1 << (cap + 1)) - 1
        bits = 1
        for h, coin in enumerate(w):
            if h != idx:
                step = coin
                while step <= cap:
                    bits = (bits | (bits << step)) & mask
                    step += step
        if any(bits & (1 << (v * j)) for j in range(1, lim)):
            return False
        if not (bits & (1 << cap)):
            return False
    return True


def distances(d, coins):
    # Single-cost shortest path: no length is taken from this graph.
    infinity = d * (1 + max(coins))
    best = [infinity] * d
    best[0] = 0
    queue = [(0, 0)]
    while queue:
        dist, r = heapq.heappop(queue)
        if dist != best[r]:
            continue
        for w in coins:
            nr = (r + w) % d
            nd = dist + w
            if nd < best[nr]:
                best[nr] = nd
                heapq.heappush(queue, (nd, nr))
    must(max(best) < infinity, "disconnected graph")
    return best


def oracle(w):
    d = max(w)
    ap = distances(d, [v for v in w if v != d])
    co = distances(d, [d - v for v in w if v != d])
    # Minimum coin count on the Ap-grid: last coin of an Ap value has an Ap predecessor.
    lens = [d + 1] * d
    lens[0] = 0
    for num in sorted(ap)[1:]:
        r = num % d
        opts = [lens[(num - v) % d] for v in w if ap[(num - v) % d] == num - v]
        must(bool(opts), "no Ap predecessor")
        lens[r] = 1 + min(opts)
    flag = all(d * lens[r] == ap[r] + co[-r] for r in range(d))
    return tuple(zip(ap, lens)), flag


def norm(t, v):
    a, b, c, e, x, y, f, g, z = t
    h, i, j, k = v
    u, k = divmod(k, e)
    h += u * f
    i += u * g
    j += u * z
    m, j = divmod(j, c)
    h += m * x
    i += m * y
    n, i = divmod(i, b)
    h += n * a
    return h, i, j, k


def revised(t):
    a, b, c, e, x, y, f, g, z = t
    n, y = divmod(y, b)
    x += n * a
    m, z = divmod(z, c)
    f += m * x
    n, g = divmod(g + m * y, b)
    f += n * a
    return a, b, c, e, x, y, f, g, z


def hlen(t, w, v, value, ep):
    a, b, c, e, x, y, f, g, z = t
    h, i, j, k = v
    base = sum(v)
    if ep == 0:
        if f:
            return base
        limit = min(s // q for s, q in ((i, g), (j, z)) if q)
        return base - max(0, g + z - e) * limit
    if ep == 2:
        step = c // math.gcd(z, c)
        cand = ((u, u * z // c) for u in range(0, value // (e * w[3]) + 1, step))
    else:
        cand = ((0, m) for m in range(h // x + 1))
    out = base
    for u, m in cand:
        ell = -((i - u * g - m * y) // b)
        if u * f + m * x + ell * a <= h:
            cost = base + u * (e - f - g - z) + m * (c - x - y) + ell * (b - a)
            out = min(out, cost)
    return out


def rows(t, w):
    a, b, c, e, x, y, f, g, z = t
    d = max(w)
    ep = w.index(d)
    out = [None] * d
    for i, j, k in itertools.product(range(b), range(c), range(e)):
        v = [0, i, j, k]
        v[ep] -= 1
        top = -norm(t, v)[0]
        for h in range(top):
            v = (h, i, j, k)
            val = sum(m * n for m, n in zip(w, v))
            r = val % d
            must(out[r] is None, "duplicate Ap row")
            out[r] = (val, hlen(t, w, v, val, ep))
    must(None not in out, "missing Ap row")
    return tuple(out)


def local(w, ls):
    d = max(w)
    for val, ln in ls:
        for coin in w:
            other, ht = ls[(val + coin) % d]
            jump = (val + coin - other) // d
            if ht + jump > ln + 1:
                return False
    return True


def corners(t, inspect=False):
    a, b, c, e, x, y, f, g, z = revised(t)
    p = b - a
    v = c - x - y
    if f:
        return v >= 0 and e >= f + g + z
    raw = g + z - e
    q = max(raw, 0)

    def pen(i, j):
        return q * min(i // g, j // z)

    ok = v >= 0 and p >= pen(b - 1, c - 1)
    for n in (0, 1):
        bot = max(0, n * b - y)
        top = min(b - 1, (n + 1) * b - 1 - y)
        if bot <= top:
            ok &= v + n * p >= pen(top, c - 1)
    for m in (0, 1):
        lo = max(0, m * c - z)
        hi = min(c - 1, (m + 1) * c - 1 - z)
        for n in (0, 1, 2):
            low = max(0, n * b - g - m * y)
            high = min(b - 1, (n + 1) * b - 1 - g - m * y)
            if lo <= hi and low <= high and (m or n):
                ok &= n * p + m * v >= raw + pen(high, hi)
    if inspect:
        events = Counter()
        for i, j in itertools.product(range(b), range(c)):
            m, jj = divmod(j + z, c)
            n, ii = divmod(i + g + m * y, b)
            new = pen(ii, jj)
            exp = 0 if m or n else pen(i, j) + q
            must(new == exp, "carry reset")
            events[(m, n)] += 1
            if m and n and ii >= g and q > 0:
                events["second still high"] += 1
        return ok, events
    return ok


def walls(t):
    a, b, c, e, x, y, f, g, z = t
    if f:
        return e >= f + g + z
    m = (b - 1) // g
    n = (c - 1) // z
    q = max(0, g + z - e)
    return q * min(m + 1, n) <= b - a and q * min(m, n + 1) <= c - a


def compare(t, inspect=False):
    w = weights(t)
    ref, decision = oracle(w)
    candidate = rows(t, w)
    must(candidate == ref, "Ap minima: " + str(t))
    must(local(w, candidate) == decision, "local ACM: " + str(t))
    ep = w.index(max(w))
    events = Counter()
    if ep == 0:
        ret = corners(t, inspect)
        if isinstance(ret, tuple):
            ret, events = ret
        must(ret == decision, "corner: " + str(t))
        if not t[5] and t[7] < t[1] and t[8] < t[2]:
            must(walls(t) == decision, "two walls: " + str(t))
    return ep, int(decision), events

WIT = (
    (1, 3, 4, 3, 1, 0, 0, 2, 3),
    (2, 3, 5, 5, 2, 0, 0, 2, 4),
    (2, 3, 7, 3, 2, 0, 0, 1, 6),
)


def small():
    for a, b, c, e in itertools.product(range(1, 3), range(3, 6), range(2, 6), range(2, 5)):
        for x, y in ((a, 0), (2, 1)):
            for f, g, z in itertools.product(range(2), range(b), range(c)):
                t = a, b, c, e, x, y, f, g, z
                if is_type(t):
                    yield t


def hostile():
    # Bias toward Y just below B, high G and near-full last-digit increments.
    seen = set()
    rng = random.Random(5726)
    while len(seen) < 120:
        b = rng.choice((7, 9, 11, 13, 17, 19, 23))
        c = rng.randrange(5, 14)
        e = rng.randrange(2, 11)
        t = (rng.randrange(1, 4), b, c, e, rng.randrange(1, 4), b - rng.randrange(1, 4),
             0, rng.randrange(1, b), rng.randrange(1, c))
        w = weights(t)
        if t not in seen and max(w) == w[0] and is_type(t):
            seen.add(t)
            yield t


def checks():
    gold = ((36, 12, 9, 17), (75, 50, 30, 44), (63, 42, 18, 50))
    for t, w, answer in zip(WIT, gold, (1, 1, 0)):
        must(weights(t) == w and is_type(t), "named witness")
        must(compare(t)[1] == answer, "witness decision")
    # Nonminimal presentations still represent all listed degree-one variables, not the minimal subset.
    for w in itertools.combinations(range(1, 11), 4):
        if math.gcd(*w) == 1:
            ls, answer = oracle(w)
            must(local(w, ls) == answer, "arbitrary tuple")
    count = Counter()
    end = Counter()
    nonmin = Counter()
    for t in small():
        k = 3 if t[5] else 2
        ep, ans, _ev = compare(t)
        count[k, ans] += 1
        end[k, ep + 1] += 1
        nonmin[k] += int(1 in t[:4])
    print("box", sorted(count.items()), "endpoints", sorted(end.items()), "redundant", sorted(nonmin.items()))

    extra = 0
    extra_yes = 0
    for b, a, c, e in itertools.product(range(5, 9), range(2, 6), range(1, 5), range(1, 5)):
        if not c < a < b:
            continue
        for f, g, z in itertools.product(range(2), range(b), range(c + 1)):
            t = a, b, c, e, a, 0, f, g, z
            w = weights(t)
            if is_type(t) and w[2] == max(w):
                extra_yes += compare(t)[1]
                extra += 1
                if extra >= 120:
                    break
        if extra >= 120:
            break
    must(extra >= 100, "third endpoint coverage")
    print("additional Case 2 D=a3", extra, "ACM", extra_yes)
    ev = Counter()
    tot = yes = 0
    for t in hostile():
        ep, ans, events = compare(t, True)
        ev.update(events)
        yes += ans
        tot += 1
    must(ev["second still high"] > 0 and ev[1, 2] > 0, "missing adversarial carry coverage")
    print("high-Y Case 3", tot, "ACM", yes, "digit-still-high", ev["second still high"], "n=2", ev[1, 2])
    # Unnormalised RHS; preserve weights and all exact Ap rows.
    mixed = 0
    for t in small():
        a, b, c, e, x, y, f, g, z = t
        raw = (a, b, c, e, x, y + b, f + x + a, g + b + y, z + c)
        w = weights(raw)
        if len(set(w)) < 4 or math.gcd(*w) != 1:
            continue
        must(weights(revised(raw)) == w, "normalise RHS")
        compare(raw)
        mixed += 1
        if mixed >= 64:
            break
    for n in range(4, 29):
        if n % 3:
            t = (1, n, 2 * n - 3, 2, 1, 0, 0, 1, 2)
            must(is_type(t) and compare(t)[1], "ACM7")
    print("unnormalised triangular presentations", mixed, "ACM7 n<=28",
          sum(1 for n in range(4, 29) if n % 3))


def probe():

    for t in ((1, 3, 2, 2, 2, 1, 1, 1, 1), (1, 4, 2, 3, 2, 1, 1, 3, 0)):
        compare(t)
    for a, b, c in itertools.product(range(1, 3), range(3, 9), range(3, 9)):
        if a >= min(b, c):
            continue
        for g, z, e in itertools.product(range(1, b), range(1, c), range(1, 6)):
            t = a, b, c, e, a, 0, 0, g, z
            must(walls(t) == corners(t), "isolated walls")


    # Small, deterministic, independent property tests used to reject each physical mutant.
    for t in WIT:
        compare(t)
    for w in itertools.combinations(range(1, 9), 4):
        if math.gcd(*w) == 1:
            ls, ans = oracle(w)
            must(local(w, ls) == ans, "generic local")
    for raw in ((2, 7, 11, 4, 4, 19, 3, 25, 23), (1, 5, 7, 3, 2, 3, 2, 0, 4)):
        w = weights(raw)
        T = revised(raw)
        must(weights(T) == w and T[5] < T[1] and T[7] < T[1] and T[8] < T[2], "normalise RHS")
        for v in itertools.product((-9, 0, 34), repeat=4):
            h, i, j, k = norm(raw, v)
            must(0 <= i < raw[1] and 0 <= j < raw[2] and 0 <= k < raw[3], "digit interval")
            must(sum(m * n for m, n in zip(v, w)) == h * w[0] + i * w[1] + j * w[2] + k * w[3], "weight")
    # Test the row-length formula itself even when optimal transformations are not visible in final ACM bits.
    rng = random.Random(617)
    for rep in range(110):
        b, c, e = rng.randrange(2, 8), rng.randrange(2, 8), rng.randrange(1, 7)
        a = rng.randrange(1, b)
        t = (a, b, c, e, rng.randrange(1, 5), rng.randrange(0, 8), rng.randrange(0, 3),
             rng.randrange(b + 3), rng.randrange(c + 3))
        w = weights(t)
        if math.gcd(*w) == 1 and len(set(w)) == 4 and sum(d != 0 for d in t[6:]) >= 2:
            compare(t, True)
    # Direct inequality and reset profiles for rectangles, checked against actual numerical semigroups above.
    rng = random.Random(649)
    for rep in range(1400):
        b, c = rng.randrange(2, 10), rng.randrange(2, 10)
        a, e = rng.randrange(1, b), rng.randrange(1, 12)
        g, z = rng.randrange(1, b), rng.randrange(1, c)
        x, y = rng.randrange(1, c + 1), rng.randrange(b)
        t = (a, b, c, e, x, y, 0, g, z)

        def pot(i, j):
            return max(0, g + z - e) * min(i // g, j // z)

        def cost(i, j, k):
            v = norm(t, (0, i, j, k))
            return sum(v) - pot(v[1], v[2])

        good = True
        for i, j in itertools.product(range(b), range(c)):
            base = i + j - pot(i, j)
            good &= cost(i + 1, j, 0) <= base + 1
            good &= cost(i, j + 1, 0) <= base + 1
            good &= cost(i, j, e) <= base + e
        must(corners(t, True)[0] == good, "corner equivalence")
        if not y and x == a and c > a:
            must(walls(t) == good, "walls equivalence")


EDITS = (
    (24, "b * c", "b + c"),
    (25, "a * c", "a + c"),
    (26, "y * a", "y * b"),
    (27, "z * (x * b + y * a)", "z * (x * a + y * b)"),
    (97, "+=", "-="),
    (98, "+=", "-="),
    (99, "+=", "-="),
    (101, "+=", "-="),
    (102, "+=", "-="),
    (104, "+=", "-="),
    (111, "+=", "-="),
    (113, "+=", "-="),
    (114, "+", "-"),
    (115, "+=", "-="),
    (127, "max(0, g + z - e)", "max(0, g + z - e - 1)"),
    (127, "- max", "+ max"),
    (126, "min(", "max("),
    (133, "= base", "= base - 1"),
    (138, "min", "max"),
    (150, "[0]", "[0] + 1"),
    (149, "-= 1", "-= 2"),
    (153, "= sum", "= 1 + sum"),
    (166, "- other", "+ other"),
    (167, ">", ">="),
    (177, "e >=", "e >"),
    (174, "b - a", "b + a"),
    (175, "- x", "- 1 - x"),
    (178, "z - e", "z - e + 1"),
    (179, "max(raw, 0)", "0"),
    (182, "min(", "max("),
    (184, "p >=", "p >"),
    (189, "v + n", "v - n"),
    (187, "- 1 - y", "- 1 + y"),
    (191, "m * c - z", "m * c + z"),
    (192, "- 1 - z", "- 1 + z"),
    (194, "- g", "+ g"),
    (195, "- g", "+ g"),
    (197, "n * p + m * v", "m * p + n * v"),
    (197, ">= raw", "> raw"),
    (203, "pen(ii, jj)", "pen(ii, j)"),
    (204, "m or n", "m and n"),
    (201, "j + z", "j - z"),
    (217, "b - 1", "b - 2"),
    (218, "c - 1", "c - 2"),
    (220, "m + 1", "m + 2"),
    (220, "n + 1", "n + 2"),
    (220, "<= b", "< b"),
    (220, "<= c", "< c"),
    (88, "1 +", "2 +"),
    (89, "co[-r]", "co[r]"),
    (122, "sum(v)", "sum(v) + 1"),
    (132, "h // x + 1", "1"),
    (135, "- m * y", "+ m * y"),
    (129, "c // math.gcd(z, c)", "c + 1"),
)

def mutants():
    src = Path(__file__).read_bytes()
    must(src.isascii() and b"\r" not in src and max(map(len, src.splitlines())) <= 115, "source format")
    survived = []
    for num, old, new in EDITS:
        lines = src.decode("ascii").splitlines(True)
        orig = lines[num - 1]
        must(orig.count(old) == 1, "mutation anchor " + str(num))
        lines[num - 1] = orig.replace(old, new)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp, "variant.py")
            path.write_bytes("".join(lines).encode("ascii"))
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            pr = subprocess.run(args + [str(path), "--probe"], stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE, timeout=60, check=False)
            if (pr.returncode, pr.stdout, pr.stderr) != (7, b"REFUSED\n", b""):
                survived.append((num, old, new, pr.returncode, pr.stdout[:80], pr.stderr[-160:]))
    must(not survived, "mutations not cleanly rejected: " + str(survived))
    print("physical single-line semantic mutants cleanly rejected:", len(EDITS))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--probe"]:
        try:
            probe()
        except Mismatch:
            print("REFUSED")
            return 7
        return 0
    checks()
    probe()
    mutants()
    return 0


if __name__ == "__main__":
    sys.exit(main())

