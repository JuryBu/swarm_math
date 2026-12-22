#!/usr/bin/env python3
"""Exact independent finite certificates accompanying Erdős 158, stage."""
import ast
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from random import Random
import sys
from types import SimpleNamespace


class CheckError(RuntimeError):
    pass


def energy(xs):
    u = Counter()
    diag = set()
    for i, a in enumerate(xs):
        diag.add(2 * a)
        for b in xs[:i + 1]:
            u[a + b] += 1
    ordered = {s: 2 * v - (s in diag) for s, v in u.items()}
    e4 = sum(z * z for z in ordered.values())
    single = sum(v == 1 and s not in diag for s, v in u.items())
    k = len(xs)
    defect = e4 - 4 * k * k + 3 * k + 4 * single
    return max(u.values(), default=0), e4, single, defect


def cube(h, d, t):
    pts = {0}
    for step in (h, d, t):
        pts |= {x + step for x in pts}
    target = h + d + t
    pairs = sorted((x, target - x) for x in pts if 2 * x <= target)
    return len(pts), pairs


def fiber(xs, h):
    pool = set(xs)
    starts = sorted(x for x in pool if x + h in pool)
    by = {}
    for a, b in combinations(starts, 2):
        by.setdefault(b - a, []).append(a)
    repeated = sorted((d, v) for d, v in by.items() if len(v) >= 2)
    cut = None
    if repeated and repeated[0][0] == h:
        cut = repeated[0][1][0] + h
    return starts, repeated, [x for x in starts if x != cut]


def slots(m, v):
    return [tuple(((ell * m + (i + ell * j) % m), (j + ell) % v) for ell in range(3))
            for i in range(m) for j in range(v)]


def charged(cells, labels):
    marked = set()
    spoiled = 0
    for slot in cells:
        inds = [x for x, _ in slot]
        if len({labels[x] for x in inds}) == 1:
            marked.update(inds)
            spoiled += 1
    return spoiled, len(marked)


def rate_polynomial(a, b):
    return a * a + 4 * a * b - 2 * b * b


def pack_pair(s, t):
    value = shift = 0
    width = 1
    while s or t:
        mask = (1 << width) - 1
        value += ((s & mask) + ((t & mask) << (width + 1))) << shift
        s >>= width
        t >>= width
        shift += 2 * (width + 1)
        width += 1
    return value


def unpack_sum(v):
    out_s = out_t = shift = 0
    j = 1
    while v:
        unit = j + 1
        cap = (1 << unit) - 1
        out_s += (v & cap) << shift
        out_t += ((v >> unit) & cap) << shift
        v >>= 2 * unit
        shift += j
        j += 1
    return out_s, out_t


def block_data(xs, n):
    blocks = [[] for _ in range(n)]
    for v in xs:
        if 1 <= v <= n * n:
            blocks[(v - 1) // n].append(v)
    diffs = Counter()
    for group in blocks:
        for a, b in combinations(sorted(group), 2):
            diffs[b - a] += 1
    b = [len(g) for g in blocks]
    return b, sum(z * z for z in b), sum(k - 1 for k in diffs.values()), sorted(diffs)


def envelope(b, m):
    n = 4 ** m
    if len(b) != n:
        raise ValueError("invalid block count")
    scales = [sum(b[:4 ** j]) for j in range(m + 1)]
    c2 = min(Fraction(z * z, n * 4 ** j) for j, z in enumerate(scales))
    return scales, c2 * n * Fraction(3 + m, 3)


def peel(xs, offsets):
    pts = set(xs)
    deleted = set()
    for h in offsets:
        left = {a for a in pts if a + h in pts}
        deleted.update(left)
        deleted.update(a + h for a in left)
    return sorted(pts - deleted)


def admissible_tail(lower, r, n, rem_energy):
    # lower <= (sqrt(upper_removed)+sqrt(rem_energy))^2, exactly.
    upper = (2 * r * r + 3 * r) * n
    gap = lower - upper - rem_energy
    return upper, gap <= 0 or gap * gap <= 4 * upper * rem_energy


def color_limit(r, colors):
    # If all colors are C4-free, some class has e >= ceil(r^2/colors).
    # Cauchy and pair budget imply e(e-r) <= r^2(r-1).
    low = (r * r + colors - 1) // colors
    return low, low * (low - r) > r * r * (r - 1)


def glue(old, block):
    vals = sorted(set(block))
    low, high = min(vals), max(vals)
    diam = high - low
    last = max(old, default=0)
    if any(b - a <= last for a, b in zip(vals, vals[1:])):
        raise ValueError("cross gaps too short")
    shift = diam + 2 * last + 1
    return sorted(old) + [shift + v - low for v in vals]


def expect(test, name):
    if not test:
        raise CheckError(name)


def rep_oracle(xs):
    return Counter(a + b for a, b in combinations_with_replacement(sorted(xs), 2))


class Buffer(list):
    """Stdlib adapter for scalar fill, like the JIT array buffers."""
    def __setitem__(self, key, val):
        if isinstance(key, slice) and isinstance(val, int):
            return super().__setitem__(key, [val] * len(self[key]))
        return super().__setitem__(key, val)


def tests(v, tr, full):
    counts = [0, 0, 0]
    # Every subset of 1..10, including diagonal triples and invalid sets, in the full run.
    examples = [[], [1], [1, 2, 3, 4], [1, 2, 3, 4, 5], [2, 4, 6, 8, 11], [1, 3, 7, 9, 11, 21], [1, 5, 8, 14, 18]]
    if full:
        examples += [[j + 1 for j in range(10) if (mask >> j) & 1] for mask in range(1 << 10)]
    for xs in examples:
        reps = rep_oracle(xs)
        good = max(reps.values(), default=0) <= 2
        counts[0] += int(good)
        cap, e, single, defect = v.energy(xs)
        signed = Counter(a - b for a in xs for b in xs)
        sref = sum(k == 1 and not any(2 * a == s for a in xs) for s, k in reps.items())
        pref = sum(4 * (k - 2) * (k - int(s in {2 * a for a in xs})) for s, k in reps.items() if k >= 3)
        expect((cap, e, single, defect) == (max(reps.values(), default=0), sum(z * z for z in signed.values()), sref, pref), "energy oracle")
        expect((defect == 0) == good, "energy slack classification")
        if not good:
            continue
        for h in range(1, 11):
            starts, dup, kept = v.fiber(xs, h)
            true = [a for a in xs if (a + h) in xs]
            dd = Counter(b - a for a, b in combinations(true, 2))
            expected = [(d, [a for a in true if a + d in true]) for d in sorted(dd) if dd[d] > 1]
            expect((starts, dup) == (true, expected), "fiber oracle")
            if dup:
                d, os_ = dup[0]
                expect(len(dup) == 1 and d == h and os_ == [os_[0], os_[0] + h], "only four-AP")
                expect(kept == [a for a in true if a != os_[0] + h], "four-AP repair")
            expect(max(rep_oracle(kept).values(), default=0) <= 1, "single deletion Sidon")
            counts[1] += 1
    for h, d, t in product(range(1, 9 if full else 4), repeat=3):
        pts = {i * h + j * d + k * t for i, j, k in product((0, 1), repeat=3)}
        reps = [(a, b) for a, b in combinations_with_replacement(sorted(pts), 2) if a + b == h + d + t]
        expect(v.cube(h, d, t) == (len(pts), reps), "full cube witnesses")
        expect((len(reps) == 2) == (h == d == t), "sharp degeneracy")
    for m, v0 in ((3, 3), (5, 3), (7, 5)):
        cells = v.slots(m, v0)
        expect(len(cells) == m * v0 and set(xy for row in cells for xy in row) == set(product(range(3 * m), range(v0))), "all abstract keys")
        for pos, row in enumerate(cells):
            i0, j0 = divmod(pos, v0)
            expect(row == tuple((m * ell + (i0 + j0 * ell) % m, (ell + j0) % v0) for ell in range(3)), "labeled key incidence")
            expect(len({y for _, y in row}) == 3, "three different small endpoints")
        for x in range(3 * m):
            mates = [u for row in cells if any(t == x for t, _ in row) for u, _ in row if u != x]
            expect(len(mates) == 2 * v0 and len(set(mates)) == len(mates), "conditionally independent incident slots")
    m = v0 = 3
    cells = v.slots(m, v0)
    free_total = spoiled_total = 0
    for mask in range(1 << 9):
        labels = [(mask >> i) & 1 for i in range(9)]
        spoiled, gone = v.charged(cells, labels)
        free_total += 9 - gone
        spoiled_total += spoiled
    expect((free_total, spoiled_total) == (1944, 1152), "exact random-label expectation")
    expect(v.rate_polynomial(4, 9) == -2 and v.rate_polynomial(9, 20) == 1, "sharp sign change")
    digit_groups = [(0, 0), (1, 1), (6, 7), (17, 53), (64, 63), (222, 655)]
    for a, b in digit_groups:
        for c, d in digit_groups:
            ea = v.pack_pair(a, b)
            eb = v.pack_pair(c, d)
            expect(v.unpack_sum(ea + eb) == (a + c, b + d), "guarded sum decoding")
            for k in range(1, 5):
                orig_bound = 1 << (k * (k + 1) // 2)
                encoded_bound = 1 << (k * (k + 1) + 2 * k)
                expect((ea < encoded_bound) == (max(a, b) < orig_bound), "exact digit cutoff")
    sid = [1, 2, 4, 8, 16, 32, 64, 128]
    for k in range(1, 7):
        grid_values = [v.pack_pair(a, b) for a, b in product(sid[:k], repeat=2)]
        expect(len(set(grid_values)) == k * k and max(rep_oracle(grid_values).values()) == (1 if k == 1 else 2), "digital full grid")
    for m in range(1, 5):
        n = 4 ** m
        b = [3 * (2 ** m)]
        for j in range(1, m + 1):
            b.extend([2 ** (m - j + 1)] * (3 * (4 ** (j - 1))))
        z, bound = v.envelope(b, m)
        expect(z == [3 * 2 ** (m + j) for j in range(m + 1)] and bound == sum(x * x for x in b), "exact least-squares extremizer")
        expect(v.envelope([3] + [0] * (n - 1), m)[1] == Fraction(9 * (3 + m), 3 * n), "last scale limiting")
        for _ in range(9):
            rng = Random(158 + _ + n)
            zz = [rng.randrange(1, 19) for i in range(n)]
            cc, lower = v.envelope(zz, m)
            target = min(Fraction(sum(zz[:4 ** j]) ** 2, 4 ** j) for j in range(m + 1)) * Fraction(3 + m, 3)
            expect(lower == target and lower <= sum(x * x for x in zz), "envelope dual")
    sets = [[1, 2, 3, 4, 6, 8, 12, 16], [1, 2, 3, 5, 9, 15, 16, 17, 64, 256, 257, 258]]
    for xs in sets:
        for n in (4, 16):
            for ds in ([], [1], [2, 3], [1, 5, 7]):
                rest = v.peel(xs, ds)
                hits = {x for x in xs if any(abs(x - y) in ds for y in xs)}
                expect(rest == sorted(set(xs) - hits), "both endpoints")
                bins, sq, extra, used = v.block_data(rest, n)
                bins0 = [sum(j * n < x <= (j + 1) * n for x in rest) for j in range(n)]
                pairs = [b - a for a, b in combinations(rest, 2) if 1 <= a <= b <= n * n and (a - 1) // n == (b - 1) // n]
                expect((bins, sq, extra, used) == (bins0, sum(k ** 2 for k in bins0), len(pairs) - len(set(pairs)), sorted(set(pairs))), "difference ledger")
    for lower, r, n, rem in [(64, 1, 4, 16), (16, 1, 4, 1), (90, 1, 4, 25),
                               (81, 1, 5, 16), (82, 1, 5, 16), (3, 0, 4, 2)]:
        upper, ok = v.admissible_tail(lower, r, n, rem)
        bound = 2 * r ** 2 * n + 3 * r * n
        delta = lower - bound - rem
        expect(upper == bound and ok == (delta <= 0 or max(0, delta) ** 2 <= 4 * rem * bound), "exact radical cut")
    for m in (1, 2, 3):
        n = 4 ** m
        vals = tr.bit_greedy(tr.order_for(n * n, 158, "block"))
        allbins = v.block_data(vals, n)[0]
        _, flo = v.envelope(allbins, m)
        for hs in ([], [1], [3, 4], [5, 10, n + 1]):
            rest = v.peel(vals, hs)
            vec, ee, extra, used = v.block_data(rest, n)
            _, ok = v.admissible_tail(flo, 2 * len(hs), n, ee)
            expect(ok and not (set(hs) & set(used)), "adaptive excision")
            expect(2 * extra >= ee - 3 * n - 2 * (n - 1), "tail repeats")
    for q in (2, 3, 5) if full else (2, 3):
        classes = tr.grid(q)
        r = q * q
        p = next(t for t in range(r, 2 * r) if all(t % k for k in range(2, t)))
        sref = [2 * p * i + (i * i) % p for i in range(r)]
        b0 = 2 * sref[-1] + 1
        for i, j in product(range(r), repeat=2):
            x, y = divmod(i, q)
            u, b = divmod(j, q)
            c = (y - u * x - b) % q
            expect(1 + sref[i] + b0 * sref[j] in classes[c], "grid independently decoded")
        allv = sorted(sum(classes, []))
        expected_counts = Counter(rep_oracle(allv).values())
        expect(tr.certify(allv) == [expected_counts[1], expected_counts[2]] and max(expected_counts) == 2, "product cap")
        expect(expected_counts[2] == (r * (r - 1) // 2) ** 2, "all and only rectangles")
        expect(all(max(rep_oracle(cl).values()) == 1 and len(cl) == q ** 3 for cl in classes), "affine colors")
        for k in range(1, q + 2):
            l, bad = v.color_limit(r, k)
            expect(l == -(-r * r // k) and bad == (k < q), "integral color lower certificate")
        old = [1, 2, 3, 4]
        glued = v.glue(old, allv)
        target0 = allv[-1] - allv[0] + 2 * old[-1] + 1
        expect(glued == old + [target0 + x - allv[0] for x in allv], "glued endpoints")
        expect(max(rep_oracle(glued).values()) == 2, "cross-sum certification")
        counts[2] += len(allv)
    try:
        v.glue([1, 4], [5, 9, 30])
    except ValueError:
        pass
    else:
        raise CheckError("equality at gap barrier")
    for xs, n, lo in [([2, 6], 6, 1), ([2, 4, 9, 11], 12, 7), ([1, 4, 5, 7], 19, 1), ([7], 8, 7), ([], 5, 1)]:
        rat = tr.density(xs, lo, n)
        true = min(Fraction(sum(a <= x for a in xs) ** 2, x) for x in range(lo, n + 1))
        expect(Fraction(*rat) == true, "min over all x")
    for k in (8, 19, 48):
        for fl in ("greedy", "block", "shuffle"):
            order = list(tr.order_for(k, 13, fl))
            expect(sorted(order) == list(range(1, k + 1)), "visits all candidates")
            # Independent modular permutation replay by cycle/band bounds.
            ref = list(range(1, k + 1))
            modpow = 0
            bounds = [(0, k)] if fl == "shuffle" else []
            if fl == "block":
                bounds = [(min(k, (1 << j) - 1), min(k, (1 << (j + 1)) - 1)) for j in range(k.bit_length())]
            for l0, r0 in bounds:
                for pos in reversed(range(l0 + 1, r0)):
                    modpow += 1
                    bid = (14 * pow(48271, modpow, 2147483647) % 2147483647) % (pos - l0 + 1)
                    pos2 = l0 + bid
                    ref[pos], ref[pos2] = ref[pos2], ref[pos]
            expect(order == ref, "seed/permutation replay")
            if fl == "block":
                for hi in (1, 3, 7, 15):
                    if hi <= k:
                        expect(set(order[:hi]) == set(range(1, hi + 1)), "block order")
            slow = []
            for x in order:
                if max(rep_oracle(slow + [x]).values()) <= 2:
                    slow.append(x)
            expect(tr.bit_greedy(order) == slow, "bitset moves")
            buf, mem = Buffer([87] * k), Buffer([3] * (2 * k + 1))
            cnt = tr.array_kernel(order, buf, mem)
            refmem = rep_oracle(slow)
            expect(cnt == len(slow) and buf == slow + [0] * (k - cnt), "array kernel + dirty marks")
            expect(all(mem[s] == refmem[s] for s in range(len(mem))), "array kernel + dirty slots")
    for n, lo, num, den in [(8, 1, 0, 1), (8, 1, 2, 1), (9, 4, 7, 3), (8, 1, 1, 1), (8, 4, 4, 1), (7, 6, 5, 1)]:
        vals, _ = tr.optimum(n, lo, num, den)
        truths = []
        for mask in range(1 << n):
            arr = [j + 1 for j in range(n) if (mask >> j) & 1]
            if max(rep_oracle(arr).values(), default=0) > 2:
                continue
            if all(den * sum(a <= t for a in arr) ** 2 >= num * t for t in range(lo, n + 1)):
                truths.append(len(arr))
        expect((vals is None) == (not truths), "exact feasibility")
        if vals is not None:
            expect(len(vals) == max(truths) and max(rep_oracle(vals).values(), default=0) <= 2, "exact optimality")
            expect(all(den * sum(a <= t for a in vals) ** 2 >= num * t for t in range(lo, n + 1)), "returned profile")
    if full:
        line = [1, 2, 3, 5, 6, 8, 12, 15, 20, 23]
        expect(max(rep_oracle(line).values()) == 2, "finite maximin witness")
        ratio = min(Fraction(sum(a <= x for a in line) ** 2, x) for x in range(8, 27))
        expect(ratio == Fraction(36, 11), "attained exact floor")
        frontier = [()]
        sizes = []
        # Independent breadth-first oracle: no SAT bitset, no incumbent and no upper bound prune.
        for x in range(1, 27):
            halves = frontier + [a + (x,) for a in frontier if max(rep_oracle(a + (x,)).values()) <= 2]
            frontier = [a for a in halves if x < 8 or 11 * len(a) ** 2 > 36 * x]
            sizes.append(len(frontier))
        expect(not frontier and sizes[6] > 0, "strict floor impossible breadth-first")
        lo, _ = tr.optimum(26, 8, 36, 11)
        hi, _ = tr.optimum(26, 8, 64, 19)
        expect(lo is not None and hi is None, "optimizer finite gap")
    return counts


def load(src, label):
    space = {"__name__": "isolated_core", "__file__": label}
    exec(compile(src, label, "exec"), space)
    return SimpleNamespace(**space)


# The left code strings are split once by the marker ~. Thus every
# actual anchor occurs just once in the WHOLE target source, not in this table.
SPECS = """
v energy;diag.add(2 * ~a);diag.add(a)
v energy;u[a + b] ~+= 1;u[a + b] += 2
v energy;2 * v - (s ~in diag);2 * v + (s in diag)
v energy;+ 3 * k + 4 * ~single;+ 2 * k + 4 * single
v cube;for step in (h, d, ~t):;for step in (h, d, h):
v cube;target = h + d + ~t;target = h + d + h
v cube;if 2 * x <= ~target);if 2 * x < target)
v fiber;if x + h in ~pool);if x - h in pool)
v fiber;if len(v) >= ~2);if len(v) > 2)
v fiber;cut = repeated[0][1][0] + ~h;cut = repeated[0][1][0]
v slots;i + ell * ~j;i + (ell + 1) * j
v slots;(j + ell) % ~v);(j - ell) % v)
v charged;if len({labels[x] for x in inds}) == ~1:;if len({labels[x] for x in inds}) == 2:
v charged;marked.update(~inds);marked.update(inds[:1])
v rate_polynomial;4 * a * b - 2 * b * ~b;3 * a * b - 2 * b * b
v rate_polynomial;return a * a + 4 * a * ~b;return 2 * a * a + 4 * a * b
v pack_pair;mask = (1 << ~width) - 1;mask = (1 << width)
v pack_pair;((t & mask) << (width + ~1));((t & mask) << width)
v unpack_sum;out_s += (v & cap) << ~shift;out_s += (v & cap)
v unpack_sum;shift += ~j;shift += unit
v block_data;1 <= v <= n * ~n:;1 <= v < n * n:
v block_data;blocks[(v - 1) // ~n];blocks[((v - 1) // n + 1) % n]
v block_data;sum(k - 1 for k in ~diffs.values());sum(k for k in diffs.values())
v envelope;sum(b[:4 ** ~j]);sum(b[:4 ** j - 1])
v envelope;n * 4 ** j) for j, z in ~enumerate(scales));n * 2 ** j) for j, z in enumerate(scales))
v envelope;c2 * n * Fraction(3 + m, ~3);c2 * n * Fraction(3 + m, 4)
v peel;deleted.update(~left);deleted.update(())
v peel;deleted.update(a + h for a in ~left);deleted.update(a for a in left)
v admissible_tail;2 * r * r + 3 * ~r;2 * r * r + 2 * r
v admissible_tail;gap <= 0 or gap * gap <= 4 * upper * ~rem_energy;gap <= 0 or gap * gap < 4 * upper * rem_energy
v color_limit;(r * r + colors - ~1) // colors;(r * r) // colors
v color_limit;low * (low - ~r) >;low * (low + r) >
v glue;if any(b - a <= last for a, b in ~zip(vals, vals[1:])):;if any(b - a < last for a, b in zip(vals, vals[1:])):
v glue;shift = diam + 2 * last + ~1;shift = diam + last + 1
t certify;sums[a + vals[j]] ~+= 1;sums[a + vals[j]] += 0
t certify;return [hist[1], ~hist[2]];return [hist[1], hist[1]]
t density;if start <= n - 1 <= ~end;if start < n - 1 <= end
t density;if b * b * x < a * a * ~y:;if b * b * x > a * a * y:
t fill_order;min(n, 2 * lo + ~1);min(n, 3 * lo + 1)
t fill_order;k = lo + state % (j - lo + ~1);k = lo + state % (j - lo)
t bit_greedy;if delta & ~full:;if delta & seen:
t bit_greedy;full |= seen & ~delta;full |= seen | delta
t bit_greedy;seen |= ~delta;seen = delta
t array_kernel;counts[:] = ~0;counts[:] = 1
t array_kernel;marks[:] = ~0;marks[:] = 1
t array_kernel;if counts[v + v] >= ~2:;if counts[v + v] >= 1:
t array_kernel;counts[v + marks[i]] ~+= 1;counts[v + marks[i]] += 0
t optimum;if pos > start and held * held * floor_den < (pos - 1) * ~floor_num:;if pos > start and held * held * floor_den <= (pos - 1) * floor_num:
t optimum;if not (delta & ~full):;if not (delta & seen):
t optimum;seen | delta, full | (seen & delta), held + ~1);seen | delta, full | delta, held + 1)
t grid;m = 2 * max(s) + ~1;m = 2 * max(s)
t grid;classes[(y - slope * x - cut) % ~q];classes[(y + slope * x - cut) % q]
""".strip().splitlines()


def hygiene(raw):
    expect(not raw.startswith(bytes.fromhex("efbbbf")) and b"\r" not in raw and raw.endswith(b"\n"), "encoding")
    expect(max(map(len, raw.splitlines())) <= 240, "byte width")
    src = raw.decode("utf-8", errors="strict")
    nodes = list(ast.walk(ast.parse(src, feature_version=(3, 9))))
    for node in nodes:
        expect(not isinstance(node, ast.Assert) and type(node).__name__ != "Match", "AST assert or match")
        expect(not (isinstance(node, ast.Attribute) and node.attr == "bit_count"), "AST bit count")
        expect(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "AST nonintegral literal")
        expect(not (isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div)), "AST true division")
        expect(not (isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow)
                    and isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub)), "AST negative pow")
    return src


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    home = Path(__file__).resolve().parent
    names = {"v": "verify_erdos158_b22_dispersion_and_barriers.py", "t": "engine_erdos158_b22_block.py"}
    sources = {k: hygiene(home.joinpath(f).read_bytes()) for k, f in names.items()}
    cores = {k: load(s, names[k]) for k, s in sources.items()}
    counts = tests(cores["v"], cores["t"], True)
    killed = 0
    orders = set()
    for entry in SPECS:
        f, anchor, new = entry.split(";")
        k, func = f.split()
        old = anchor.replace("~", "")
        src = sources[k]
        expect(src.count(old) == 1, "nonunique anchor: " + old)
        idx = src.index(old)
        line = src[:idx].count("\n") + 1
        funcs = [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == func]
        expect(len(funcs) == 1 and funcs[0].lineno < line <= funcs[0].end_lineno, "not production")
        expect((k, old) not in orders, "duplicate")
        orders.add((k, old))
        variant = load(src.replace(old, new), names[k])
        try:
            tests(variant if k == "v" else cores["v"], variant if k == "t" else cores["t"], False)
        except CheckError:
            killed += 1
        else:
            raise CheckError("survived: " + old)
    expect(killed == len(SPECS) and killed >= 25, "mutation floor")
    print("PASS e158_b22 | all 1024 masks on [1,10] plus 7 fixtures | B22 valid incl. fixtures=%d | fiber checks=%d" % (counts[0], counts[1]))
    print("512 cubes; exact four-adic envelopes + adaptive peels; grid q=2,3,5 cells=%d; exact [8,26] maximin squared=36/11" % counts[2])
    print("512 labelings: survivor sum=1944 | greedy bitmap/dirty array/oracle agree | production mutations %d/%d | integer Python 3.9" % (killed, len(SPECS)))


if __name__ == "__main__":
    main()
