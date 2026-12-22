"""Exact integer slot charges, twin deletions and prefix checks, Python 3.9 stdlib."""
import argparse
import ast
import hashlib
import json
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path


class CheckError(RuntimeError):
    pass


# PRODUCTION START
def ledger(low, bands, selectors, slots):
    hi = tuple(x for band in bands for x in band)
    out = {}
    for m in slots:
        bg = sum(m <= u + v < m + 1 for a in (low, hi) for u, v in combinations_with_replacement(a, 2))
        cols = []
        for band, sel in zip(bands, selectors):
            hits = sum(m <= u + c < m + 1 for u in sel.get(m, ()) for c in band)
            cols.append(hits)
        out[m] = (bg, tuple(cols))
    return out


def grid(p):
    axis = tuple(2 * p * i + i * i % p for i in range(p))
    radix = 4 * p * p + 1
    return axis, radix, {(i, j): axis[i] + radix * axis[j] for i, j in product(range(p), repeat=2)}


def twins(p, prior=0, level=1):
    _, _, g = grid(p)
    layers = []
    for m, shift in ((2 * level - 1, 10), (2 * level, 30)):
        raw = {ij: shift * p ** 4 + a for ij, a in g.items()}
        width = (2 * max(raw.values())).bit_length()
        prior = max(prior, m + 2) + width
        layers.append({ij: Fraction(v * ((1 << prior) + 1), 1 << prior) for ij, v in raw.items()})
    return layers, prior


def excess(p, cells):
    rows = Counter(i for i, j in cells)
    cols = Counter(j for i, j in cells)
    paths = sum((rows[i] - 1) * (cols[j] - 1) for i, j in cells)
    n4 = 0
    for i, j in combinations(range(p), 2):
        common = sum((i, k) in cells and (j, k) in cells for k in range(p))
        n4 += common * (common - 1) // 2
    return paths, n4, paths - 2 * n4


def companions(p, cells):
    hits = []
    for i, j in combinations(range(p), 2):
        overlap = [k for k in range(p) if (i, k) in cells and (j, k) in cells]
        if len(overlap) < 4:
            continue
        wing = max(2, len(overlap) // 4)
        left = combinations(overlap[:wing], 2)
        right = combinations(overlap[-wing:], 2)
        for (a, b), (c, d) in zip(left, right):
            hits.append((i, j, a, b, c, d))
    return hits


def frontier(limit, num, den):
    # Independent unbounded integers; no fixed first point. DFS by last added point.
    # Monotone tail and gap transitions; seeded at the real cutoff of the first 8 positions.
    scale = 2 * limit * limit + 1
    stack = []
    for raw in range(1, 256):
        xs = [j + 1 for j in range(8) if raw & (1 << j)]
        k = len(xs)
        if k * k * den < 8 * num:
            continue
        mask = once = twice = 0
        for j in xs:
            mask |= 1 << j
            inc = mask << j
            if twice & inc:
                break
            twice |= once & inc
            once |= inc
        else:
            stack.append((8, k, mask, once, twice, k * k * scale // 8))
    hist = {}
    nodes = 0
    while stack:
        p, k, mask, once, twice, b = stack.pop()
        nodes += 1
        key = (p, k)
        hist[key] = max(hist.get(key, 0), b)
        for j in range(p + 1, min(limit, 1 + k * k * den // num) + 1):
            m = mask | (1 << j)
            z = m << j
            if z & twice == 0:
                h = min(b, k * k * scale // (j - 1))
                stack.append((j, k + 1, m, once | z, twice | (once & z), h))
    ans = [0] * (limit + 1)
    for (p, k), b in hist.items():
        for u in range(p, limit + 1):
            ans[u] = max(ans[u], min(b, k * k * scale // u))
    result = []
    for u in range(8, limit + 1):
        f = Fraction(ans[u], scale).limit_denominator(limit)
        if f < Fraction(num, den):
            break
        result.append(f)
    return result, nodes


# PRODUCTION END
def check(ok, msg):
    if not ok:
        raise CheckError(msg)


def check_raw(src):
    data = src.encode("utf-8")
    check(b"\r" not in data and not data.startswith(b"\xef\xbb\xbf") and max(map(len, data.splitlines())) <= 240, "bytes")
    tree = ast.parse(src, feature_version=(3, 9))
    for n in ast.walk(tree):
        check(type(n).__name__ not in {"Assert", "Match", "Div"}, "forbidden AST")
        check(not (isinstance(n, ast.Constant) and isinstance(n.value, float)), "float")
        check(not (isinstance(n, ast.Attribute) and n.attr == "bit_count"), "bit_count")
        check(not (isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow) and isinstance(n.right, ast.UnaryOp)), "negative power")


def check_api(a):
    # Genuine rectangles in low. Both selectors land on slot 14 via *different* saturated labels.
    low = (0, 1, 4, 5, 8, 9)
    bands = ((10, 11, 12), (13, 14, 15))
    sels = ({14: (0, 1, 4, 5)}, {14: (0, 1, 8, 9)})
    obj = a["ledger"](low, bands, sels, [14, 22, 23])
    check(obj == {14: (1, (1, 2)), 22: (2, (0, 0)), 23: (2, (0, 0))}, "joint ports")
    small = a["ledger"]((0,), ((Fraction(1, 8), Fraction(1), Fraction(9, 8)),), ({0: (0,), 1: (0,)},), (0, 1))
    check(small == {0: (2, (1,)), 1: (2, (2,))}, "half open")
    s, l, g = a["grid"](3)
    check((s, l) == ((0, 7, 13), 37) and g[1, 2] == 488, "digits")
    layers, e = a["twins"](3)
    n, m = 810, 2430
    e1 = 3 + (2 * (n + max(g.values()))).bit_length()
    e2 = e1 + (2 * (m + max(g.values()))).bit_length()
    check(e == e2 and layers[0][0, 0] == n + Fraction(n, 1 << e1), "dyadic low")
    check(layers[1][0, 0] == m + Fraction(m, 1 << e2), "dyadic high")
    for cells, want in [({(0, 0), (1, 0), (1, 1)}, (1, 0, 1)), (set(product(range(3), repeat=2)), (36, 9, 18))]:
        check(a["excess"](3, cells) == want, "defect")
    full = set(product(range(9), repeat=2))
    want = [(i, j, 0, 1, 7, 8) for i, j in combinations(range(9), 2)]
    check(a["companions"](9, full) == want, "companions")
    holes = {(i, j) for i, j in full if (i + j) % 4 != 0}
    check(all(all((r, c) in holes for r in h[:2] for c in h[2:]) for h in a["companions"](9, holes)), "missing port")
    for limit, num, den in [(12, 3, 1), (16, 4, 1), (10, 1, 1)]:
        actual, count = a["frontier"](limit, num, den)
        check((tuple(str(v) for v in actual), count) == FRONT_SAMPLES[limit], "frontier")


def check_all():
    # Independent exhaustive H-by-W direct bin catalogue, not path-degree counting.
    ratios = {}
    for h, w in [(2, 3), (3, 3), (3, 4)]:
        pts = list(product(range(h), range(w)))
        a, radix, g = grid(5)
        base = [g[z] for z in pts]
        legal = 0
        maxsize = 0
        for mask in range(1 << len(pts)):
            chosen = {z for k, z in enumerate(pts) if mask & (1 << k)}
            slots = Counter(x + g[y] for x in base for y in chosen)
            d = sum(max(0, c - 2) for c in slots.values())
            u, v, x = excess(5, chosen)
            check(d == x, "raw defect")
            check(v == sum(n == 4 for n in slots.values()) and u == sum(n == 3 for n in slots.values()) + 4 * v, "raw paths")
            if not d:
                legal += 1
                maxsize = max(maxsize, len(chosen))
        check(maxsize == h + w - 2, "sharp bound")
        ratios[str((h, w))] = [legal, maxsize]
    p = 11
    layers, end = twins(p)
    bot, top = layers
    allcells = set(bot)
    outputs = []
    for cells in (allcells, {z for z in allcells if sum(z) % 5 != 0}):
        cs = Counter(int(x + y) for x in bot.values() for y in (top[z] for z in cells))
        check(sum(max(0, v - 2) for v in cs.values()) == excess(p, cells)[2], "dyadic defect")
        q = companions(p, cells)
        seen = set()
        gap = None
        for i, j, a, b, c, d in q:
            vals = []
            for k, l in ((a, b), (c, d)):
                shape = ((i, k), (i, l), (j, k), (j, l))
                lab = bot[i, k] + bot[j, l]
                check(lab == bot[i, l] + bot[j, k], "exact label")
                sums = [bot[xy] + top[z] for xy, z in zip(shape, reversed(shape))]
                check(len(set(sums)) == 4 and all(z in cells for z in shape), "distinct pairs")
                m = int(lab) + 20 * p ** 4
                check(all(m <= v < m + 1 for v in sums) and cs[m] == 4 and m not in seen, "same slot")
                seen.add(m)
                vals.append(m)
            diff = vals[1] - vals[0]
            check(diff > 0, "positive gap")
            gap = diff if gap is None else min(gap, diff)
        outputs.append([len(cells), len(q), gap, excess(p, cells)[2]])
    # Real integer B2[2], two disjoint high bands both charged at M=3000.
    _, _, gram = grid(3)
    lo = tuple(gram.values())
    first = tuple(gram[i, j] for i in (0, 1) for j in (0, 1))
    second = tuple(gram[i, j] for i in (0, 2) for j in (0, 2))
    high = ((3000,), (2987,))
    joined = lo + high[0] + high[1]
    check(max(Counter(u + v for u, v in combinations_with_replacement(joined, 2)).values()) == 2, "integral joint example")
    check(ledger(lo, high, ({3000: first}, {3000: second}), (3000,))[3000] == (0, (1, 1)), "joint integral tightness")
    # Actual dyadic points, high bands split by column (disjoint intervals); no rounding of sums before addition.
    rect = tuple(bot[i, j] for i in (0, 1) for j in (0, 10))
    dst = int(bot[0, 0] + bot[1, 10]) + 20 * p ** 4
    halves = tuple(tuple(x for (i, j), x in top.items() if (j <= 5) == cond) for cond in (True, False))
    bill = ledger(tuple(bot.values()), halves, ({dst: rect}, {dst: rect}), (dst,))
    check(bill[dst] == (0, (2, 2)), "actual fractional joint capacity breach")
    for length, pts, expected in WITNESSES:
        check(len(set(pts)) == len(pts) and min(pts) == 1 and max(pts) <= length, "witness points")
        check(max(Counter(u + v for u, v in combinations_with_replacement(pts, 2)).values()) <= 2, "witness sums")
        score = min(Fraction(sum(x <= j for x in pts) ** 2, j) for j in range(8, length + 1))
        check(score == Fraction(expected), "witness bottleneck")
    # Enumerate ALL unnormalized subsets as a separate small frontier oracle.
    for limit, num, den in [(12, 3, 1), (16, 4, 1), (10, 1, 1)]:
        best = [Fraction(0)] * (limit + 1)
        for mask in range(1 << limit):
            xs = [j + 1 for j in range(limit) if mask & (1 << j)]
            if max(Counter(u + v for u, v in combinations_with_replacement(xs, 2)).values(), default=0) > 2:
                continue
            lo = None
            for j in range(8, limit + 1):
                k = sum(x <= j for x in xs)
                f = Fraction(k * k, j)
                lo = f if lo is None else min(lo, f)
                best[j] = max(best[j], lo)
        expected = [v for v in best[8:] if v >= Fraction(num, den)]
        check(frontier(limit, num, den)[0] == expected, "all subsets")
    return ratios, outputs


MUTANTS = {
    "ledger": [("in (low, hi)", "in (low,)"), ("for c in band)", "for c in band[:1])"), ("u + c < m + 1", "u + c <= m + 1")],
    "grid": [("2 * p * i", "3 * p * i"), ("4 * p * p + 1", "4 * p * p + 2")],
    "twins": [("(2 * level, 30)", "(2 * level, 31)"), ("m + 2) + width", "m + 3) + width")],
    "excess": [("rows[i] - 1", "rows[i]"), ("paths - 2 * n4", "paths - n4"), ("common - 1", "common + 1")],
    "companions": [("overlap[:wing]", "overlap[1:wing]"), ("overlap[-wing:]", "overlap[:wing]"), ("overlap = [k for k in range(p) if (i, k) in cells and", "overlap = [k for k in range(p) if (i, k) in cells or")],
    "frontier": [("if twice & inc:", "if once & inc:"), ("z & twice == 0", "z & once == 0"), ("k * k * scale // (j - 1)", "k * k * scale // j")],
}


def check_mutations(src):
    mark = src.index("# PRODUCTION START")
    core = src[mark:src.index("# PRODUCTION END")]
    tree = ast.parse(core)
    found = {n.name for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}
    check(found == set(MUTANTS), "inventory")
    killed = 0
    for name, pairs in MUTANTS.items():
        f = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name)
        own = ast.get_source_segment(core, f)
        for old, new in pairs:
            check(core.count(old) == 1 and own.count(old) == 1, "unique function anchor " + name)
            scope = globals().copy()
            exec(compile(core.replace(old, new), "<semantic mutant>", "exec"), scope)
            try:
                check_api(scope)
            except CheckError:
                killed += 1
            else:
                raise CheckError("survived: " + old)
    return len(found), killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    par = argparse.ArgumentParser()
    par.add_argument("--inputs", type=Path)
    par.add_argument("--limit", type=int)
    par.add_argument("--cutoff", default="11/4")
    args = par.parse_args()
    src = Path(__file__).read_bytes().decode("utf-8")
    check_raw(src)
    if args.inputs is not None:
        for nm, expected in INPUT_HASHES:
            check(hashlib.sha256(args.inputs.joinpath(nm).read_bytes()).hexdigest() == expected, "source hash " + nm)
    check_api(globals())
    areas, copies = check_all()
    print(json.dumps({"stars": areas, "twins": copies, "mutation": check_mutations(src)}, sort_keys=True))
    if args.limit is not None:
        if not 8 <= args.limit <= 1600:
            raise ValueError("limit 8..1600")
        q = Fraction(args.cutoff)
        if not 1 <= q <= 4:
            raise ValueError("cutoff 1..4")
        vals, nodes = frontier(args.limit, q.numerator, q.denominator)
        vals = [str(v) for v in vals]
        print(json.dumps({"last": len(vals) + 7, "changes": [[j, v] for j, v in enumerate(vals, 8) if j == 8 or v != vals[j - 9]], "unnormalized_states": nodes}))


INPUT_HASHES = [
    ("brief_e158_l622.md", "5e5afde067353315322b63cab229d15673bd09a7eb7ab359ae7f5872bff3e2e5"),
    ("pack_e158_l622.md", "4c42d9ab6530c42d5725a68b9a3962c808282a280098f2eb69bfc845085fda61"),
    ("Python 3.9 cross-platform hygiene", "5a3ce4d6b8500245be19f5952bc9f18096cf4b565f3b1deeee11d51700801641"),
    ("e158_l459-open_problems_track-erdos158-stage.md", "12f410ca4b758b46d65340b31b091ec4a0fe6f15f86baff33c6c8b2ebb4ab8ae"),
    ("e158_dyadic-open_problems_track-erdos158-stage.md", "6e8e111178d22a92347e2e47bfc72d3c2776e2b47c1f154726053827f66bb4e6"),
    ("verify_erdos158_dyadic_unit_sum_slot_barrier.py", "fb16a1fbc6512000878931d9c182d8e5dd44a446e2767aacf6abb776fcf257a5"),
]


WITNESSES = [
    (622, (1, 2, 3, 5, 6, 8, 12, 17, 21, 29, 30, 42, 43, 62, 65, 79, 94, 104, 110, 130, 137,
           148, 176, 188, 196, 218, 247, 267, 271, 302, 317, 350, 357, 399, 420, 454, 478, 501, 520, 550, 584), "1681/622"),
    (813, (1, 2, 4, 5, 6, 10, 13, 18, 20, 29, 33, 41, 52, 55, 74, 75, 90, 112, 119, 136, 150, 165,
           175, 202, 208, 212, 233, 263, 299, 306, 341, 358, 388, 401, 428, 460, 480, 510, 536, 554, 613, 618, 665, 699, 729, 770), "2116/813"),
    (744, (1, 2, 3, 4, 6, 9, 13, 17, 19, 26, 32, 40, 52, 53, 61, 83, 95, 96, 125, 128, 136, 150,
           178, 197, 216, 234, 256, 275, 292, 321, 337, 360, 384, 405, 437, 461, 491, 513, 537, 566, 591, 631, 679, 698), "294/113"),
]


FRONT_SAMPLES = {
    12: (("9/2", "4", "18/5", "18/5", "18/5"), 95),
    16: (("9/2", "4"), 6),
    10: (("9/2", "4", "18/5"), 572),
}


if __name__ == "__main__":
    main()
