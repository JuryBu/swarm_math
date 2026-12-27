from __future__ import annotations

import ast
import itertools
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(flag, msg):
    if not flag:
        raise ValueError(msg)


def size(mask):
    return bin(mask).count("1")


@lru_cache(None)
def pairs(n):
    return tuple(itertools.combinations(range(n), 2))


def verts(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask -= b


def rows(n, code):
    inc = [0] * n
    for h, (i, j) in enumerate(pairs(n)):
        a, b = (j, i) if code >> h & 1 else (i, j)
        inc[b] |= 1 << a
    return tuple(inc)


def code_of(inc, perm):
    return sum(1 << h for h, (i, j) in enumerate(pairs(len(perm))) if inc[perm[i]] >> perm[j] & 1)


def orders(inc):
    groups = defaultdict(list)
    for i, mask in enumerate(inc):
        groups[size(mask)].append(i)
    choices = [itertools.permutations(groups[d]) for d in sorted(groups)]
    for parts in itertools.product(*choices):
        yield sum(parts, ())


def canon(inc):
    return min(code_of(inc, p) for p in orders(inc))


def aut(inc):
    base = next(orders(inc))
    start = code_of(inc, base)
    inv = tuple(base.index(i) for i in range(len(base)))
    return tuple(tuple(p[i] for i in inv) for p in orders(inc) if code_of(inc, p) == start)


@lru_cache(None)
def small(n):
    if n == 0:
        return ((),)
    keys = set()
    b = 1 << (n - 1)
    for old in small(n - 1):
        for x in range(b):
            inc = tuple(v | (0 if x >> i & 1 else b) for i, v in enumerate(old)) + (x,)
            keys.add(canon(inc))
    return tuple(rows(n, code) for code in sorted(keys))


def peel(inc, mask, k):
    while mask:
        for v in verts(mask):
            if size(inc[v] & mask) <= k:
                mask ^= 1 << v
                break
        else:
            return False
    return True


def minimal(inc, k):
    allv = (1 << len(inc)) - 1
    return min(map(size, inc)) >= k + 1 and all(peel(inc, allv ^ (1 << v), k) for v in range(len(inc)))


def sink(inc):
    n = len(inc)
    allv = (1 << n) - 1
    reached = []
    for v in range(n):
        x = 1 << v
        while True:
            y = x
            for u in verts(x):
                y |= allv ^ (inc[u] | (1 << u))
            if x == y:
                break
            x = y
        reached.append(x)
    return min(reached, key=size)


def kernel(inc, k):
    S = tuple(i for i, h in enumerate(inc) if size(h) == k + 1)
    if not S or min(map(size, inc)) < k + 1:
        return False
    if any(not any(inc[v] >> u & 1 for v in S) for u in range(len(inc))):
        return False
    inner = tuple(sum(1 << j for j, u in enumerate(S) if inc[v] >> u & 1) for v in S)
    omitted = sum(1 << S[i] for i in verts(sink(inner)))
    return peel(inc, ((1 << len(inc)) - 1) ^ omitted, k)


def masks_for(remaining, count, lo=1):
    if not count:
        if not any(remaining):
            yield ()
        return
    if max(remaining) > count or sum(remaining) < count:
        return
    live = sum(1 << i for i, d in enumerate(remaining) if d)
    must = sum(1 << i for i, d in enumerate(remaining) if d == count)
    for h in range(lo, live + 1):
        if h & ~live or h & must != must:
            continue
        rem = tuple(d - (h >> i & 1) for i, d in enumerate(remaining))
        for rest in masks_for(rem, count - 1, h):
            yield (h,) + rest


def moved(h, p):
    return sum(1 << p[i] for i in verts(h))


def crossclass(cols, group):
    for p in group:
        if tuple(sorted(moved(h, p) for h in cols)) < cols:
            return False
    return True


def stabilizer(cols, group):
    n = len(cols)
    buckets = defaultdict(list)
    for j, h in enumerate(cols):
        buckets[h].append(j)
    image = set()
    for p in group:
        changed = tuple(moved(h, p) for h in cols)
        if tuple(sorted(changed)) != cols:
            continue
        blocks = [tuple(j for j in range(n) if changed[j] == h) for h in sorted(buckets)]
        options = [itertools.permutations(buckets[h]) for h in sorted(buckets)]
        for parts in itertools.product(*options):
            q = list(range(n))
            for block, dest in zip(blocks, parts):
                for a, b in zip(block, dest):
                    q[a] = b
            image.add(tuple(q))
    return tuple(sorted(image))


@lru_cache(None)
def orbitrows(n, group):
    limit = 1 << len(pairs(n))
    seen = bytearray(limit)
    ident = tuple(range(n))
    nonid = tuple(p for p in group if p != ident)
    out = []
    for x in range(limit):
        if seen[x]:
            continue
        R = rows(n, x)
        for p in nonid:
            seen[code_of(R, p)] = 1
        out.append((R, tuple(map(size, R))))
    return tuple(out)


def join(A, cols, R):
    s = len(A)
    col_rows = tuple(sum(1 << (j + s) for j, h in enumerate(cols) if h >> i & 1) for i in range(s))
    left = tuple(a | b for a, b in zip(A, col_rows))
    return left + tuple((((1 << s) - 1) ^ h) | (r << s) for h, r in zip(cols, R))


def generate(k, n, audit=False, listing=False):
    out = Counter()
    for s in range(3, min(n, 2 * k + 3) + 1):
        r = n - s
        arcs = (k + 1) * s - s * (s - 1) // 2
        if arcs < r or (r == 0 and arcs) or n == 2 * k + 3 and r:
            continue
        if not r:
            for A in regular(n):
                need(minimal(A, k) and kernel(A, k), "lower endpoint")
                out[s, "strong"] += 1
                if listing:
                    emit(A, s, "strong")
            continue
        for A in small(s):
            rem = tuple(k + 1 - size(z) for z in A)
            if min(rem) < 0 or max(rem) > r or max(map(size, A)) == s - 1:
                continue
            K = sink(A)
            strong = size(K) == s
            shape = "strong" if strong else "split"
            group = aut(A)
            for cols in masks_for(rem, r):
                if not crossclass(cols, group):
                    continue
                grp = stabilizer(cols, group)
                low = tuple(k + 2 - s + size(h) for h in cols)
                for R, deg in orbitrows(r, grp):
                    if any(d < bound for d, bound in zip(deg, low)):
                        continue
                    T = join(A, cols, R) if audit or listing or not strong else ()
                    if strong:
                        need(r <= 2 * k + 2, "automatic remainder size")
                        ok = True
                    else:
                        ok = peel(T, ((1 << n) - 1) ^ K, k)
                    if audit:
                        need(ok == minimal(T, k), "all deletions vs kernel")
                    if not ok:
                        continue
                    if listing:
                        emit(T, s, shape)
                    out[s, shape] += 1
    return out


def regular(n):
    d = (n - 1) // 2
    bit = 1 << (n - 1)
    found = set()
    for A in small(n - 1):
        deg = tuple(map(size, A))
        if any(v not in (d - 1, d) for v in deg):
            continue
        x = sum(1 << i for i, v in enumerate(deg) if v == d)
        T = tuple(a | (0 if x >> i & 1 else bit) for i, a in enumerate(A)) + (x,)
        found.add(canon(T))
    return tuple(rows(n, c) for c in sorted(found))


def cycle(n):
    return tuple(sum(1 << ((i - j) % n) for j in range(1, (n + 1) // 2)) for i in range(n))


def core(n, split):
    L = [0] * n
    # A directed Hamilton cycle, with all unused pairs oriented in index order.
    for i, j in pairs(n):
        a, b = (j, i) if (i, j) == (int(split), n - 1) else (i, j)
        L[b] |= 1 << a
    return tuple(L)


def example(k, split):
    s = k + 3
    A = core(s, split)
    cols = tuple(1 << i for i, a in enumerate(A) for _ in range(k + 1 - size(a)))
    R = tuple((1 << j) - 1 for j in range(len(cols)))
    return join(A, cols, R)


def base_tests():
    need(tuple(len(small(i)) for i in range(7)) == (1, 1, 1, 2, 4, 12, 56), "catalog")
    for n in range(3, 7):
        for A in small(n):
            G = aut(A)
            need(all(code_of(A, p) == code_of(A, tuple(range(n))) for p in G), "aut")
            for k in [0, 1, 2]:
                need(kernel(A, k) == minimal(A, k), "kernel crosscheck")
    for k in range(1, 6):
        L = cycle(2 * k + 3)
        need(all(size(d) == k + 1 for d in L) and minimal(L, k), "regular witness")
        for split in (False, True):
            T = example(k, split)
            M = (k + 3) * (k + 2) // 2
            need(len(T) == M and minimal(T, k) and kernel(T, k), "star witness")
            S = tuple(i for i, d in enumerate(T) if size(d) == k + 1)
            need(S == tuple(range(k + 3)), "canonical critical set")
            need((size(sink(core(k + 3, split))) < k + 3) == split, "sink split")
    brute = [sum(minimal(A, 1) for A in small(n)) for n in (5, 6)]
    need(brute == [1, 5], "independent k=1")
    need(set(masks_for((1, 1), 2)) == {(1, 2)}, "column matching")
    need(set(masks_for((2, 1), 2)) == {(1, 3)}, "column overlap")
    need(len(orbitrows(3, tuple(itertools.permutations(range(3))))) == 2, "triangle orbits")


def emit(T, s, shape):
    bits = tuple(int(bool(T[j] & (1 << i))) for i, j in pairs(len(T)))
    print(s, shape, "".join(map(str, bits)))


def balanced(s):
    if s % 2:
        return cycle(s)
    return tuple(x & ((1 << s) - 1) for x in cycle(s + 1)[:s])


def spectrum(k):
    s = 2 * k + 1
    A = cycle(s)
    bins = [(1 << k) - 1, ((1 << s) - 1) ^ ((1 << k) - 1)]
    for r in range(2, s + 1):
        yield join(A, bins, rows(r, 0))
        for j, b in enumerate(bins):
            if size(b) >= 2:
                first = b & -b
                bins[j:j + 1] = [first, b ^ first]
                break
    for s in range(k + 3, 2 * k + 1):
        A = balanced(s)
        demand = tuple(k + 1 - size(h) for h in A)
        for m in range(s - k - 2 + 1):
            bins = [(1 << (2 * i)) | (1 << (2 * i + 1)) for i in range(m)]
            bins.extend(1 << i for i, v in enumerate(demand) for _ in range(v - int(i < 2 * m)))
            yield join(A, bins, rows(len(bins), 0))


def extra():
    for k in range(1, 6):
        sizes = set()
        for T in spectrum(k):
            need(minimal(T, k), "witness spectrum")
            sizes.add(len(T))
        need(sizes == set(range(2 * k + 3, (k + 3) * (k + 2) // 2 + 1)), "spectrum coverage")
    # Four-vertex split seed: x -> cyclic triple, paired to R. Residual is the regular seven.
    A = core(4, True)
    H = cycle(7)
    cols = tuple(1 if H[0] >> i & 1 else 1 << i for i in range(1, 7))
    fresh = iter((2, 4, 8))
    cols = tuple(h if h == 1 else next(fresh) for h in cols)
    R = tuple(h >> 1 for h in H[1:])
    bad = join(A, cols, R)
    need(all(size(h) == 3 for h in bad[:4]), "split seed degrees")
    need(min(map(size, bad[4:])) >= 4, "no extra critical vertex")
    need(not kernel(bad, 2) and not minimal(bad, 2), "split nonexample")
    A = core(4, False)
    cols = tuple(1 << i for i, a in enumerate(A) for _ in range(3 - size(a)))
    T = join(A, cols, rows(len(cols), 0))
    need(minimal(T, 2) and sum(size(h) == 3 for h in T) == 5, "seed is not actual S")
    need(size(sink(rows(4, 0))) == 1 and size(sink(cycle(3))) == 3, "sink extremes")
    need(len(regular(5)) == 1 and len(regular(7)) == 3, "small regular classes")


REF = {
    (1, 5): [(5, 0, 1)],
    (1, 6): [(3, 0, 2), (4, 1, 2)],
    (2, 7): [(7, 0, 3)],
    (2, 8): [(4, 8, 40), (5, 7, 113), (6, 0, 30)],
    (2, 9): [(3, 0, 224), (4, 322, 1560), (5, 94, 924), (6, 2, 48)],
    (2, 10): [(4, 1494, 6656), (5, 262, 1920)],
}


def run(quick=False, selection=None):
    base_tests()
    extra()
    sums = Counter()
    for (k, n), target in REF.items():
        if selection and selection != (k, n):
            continue
        D = generate(k, n, audit=not quick, listing=bool(selection))
        got = [(s, D[s, "split"], D[s, "strong"]) for s in sorted({t for t, _ in D})]
        need(got == target, "computed stratum mismatch " + str((k, n)))
        if not selection:
            print("k=%d n=%d split/strong=%s total=%d" % (k, n, got, sum(D.values())))
        sums[k] += sum(D.values())
    if not selection:
        need(dict(sums) == {1: 6, 2: 13707}, "family total")
        print("PASS totals=6,13707 endpoint_and_interval_witnesses_k=1..5")


# MUTATION SPECIFICATIONS
CHANGES = [
    ('size(inc[v] & mask) <= k', 'size(inc[v] & mask) < k'),
    ('min(map(size, inc)) >= k + 1', 'min(map(size, inc)) >= k + 2'),
    ('allv ^ (1 << v)', 'allv | (1 << v)'),
    ('return min(reached, key=size)', 'return max(reached, key=size)'),
    ('if size(h) == k + 1)', 'if size(h) == k + 2)'),
    ('if not any(remaining):', 'if all(remaining):'),
    ('max(remaining) > count', 'max(remaining) >= count'),
    ('sum(remaining) < count', 'sum(remaining) <= count'),
    ('if d == count)', 'if d > 0)'),
    ('range(lo, live + 1)', 'range(lo + 1, live + 1)'),
    ('if h & ~live or h & must != must:', 'if h & ~live or h & must == must:'),
    ('for h in cols)) < cols:', 'for h in cols)) <= cols:'),
    ('changed = tuple(moved(h, p) for h in cols)', 'changed = tuple(cols)'),
    ('seen[code_of(R, p)] = 1', 'seen[code_of(R, p)] = 0'),
    ('for x in range(limit):', 'for x in range((limit + 1) // 2):'),
    ('range(3, min(n, 2 * k + 3) + 1)', 'range(4, min(n, 2 * k + 3) + 1)'),
    ('arcs = (k + 1) * s', 'arcs = k * s'),
    ('if arcs < r or', 'if arcs <= r or'),
    ('rem = tuple(k + 1 - size(z)', 'rem = tuple(k - size(z)'),
    ('low = tuple(k + 2 - s + size(h)', 'low = tuple(k + 1 - s + size(h)'),
    ('if any(d < bound for d, bound in zip(deg, low)):', 'if any(d <= bound for d, bound in zip(deg, low)):'),
    ('ok = peel(T, ((1 << n) - 1) ^ K, k)', 'ok = True'),
    ('out[s, shape] += 1', 'out[s, shape] += 2'),
    ('if v == d)', 'if v == d - 1)'),
    ('if (i, j) == (int(split), n - 1)', 'if (i, j) == (0, n - 1)'),
    ('for _ in range(k + 1 - size(a)))\n    R', 'for _ in range(k - size(a)))\n    R'),
    ('for r in range(2, s + 1):', 'for r in range(3, s + 1):'),
    ('range(s - k - 2 + 1)', 'range(s - k - 3)'),
    ('if not crossclass(cols, group):', 'if False:'),
]


def mutate():
    source = Path(__file__).read_bytes().decode("ascii")
    head, tail = source.split("# MUTATION SPECIFICATIONS\n", 1)
    with tempfile.TemporaryDirectory() as name:
        for num, (old, new) in enumerate(CHANGES, 1):
            need(head.count(old) == 1, "mutation location " + str(num))
            changed = head.replace(old, new) + "# MUTATION SPECIFICATIONS\n" + tail
            ast.parse(changed)
            path = Path(name).joinpath("case_%02d.py" % num)
            path.write_bytes(changed.encode("ascii"))
            call = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run(call + [str(path), "--fault-test"], capture_output=True, timeout=60)
            need(p.returncode != 0 and b"ValueError:" in p.stderr, "surviving or invalid fault " + str(num))
            print("KILLED %02d" % num)
    print("PASS physical_mutants=%d" % len(CHANGES))


def source_policy():
    b = Path(__file__).read_bytes()
    need(b.isascii() and b.endswith(b"\n") and b"\r" not in b, "source bytes")
    need(max(map(len, b.splitlines())) <= 115 and not b.startswith(b"#!"), "source format")
    for node in ast.walk(ast.parse(b)):
        need(not isinstance(node, (ast.Div, ast.Assert)), "source operators")
        need(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "source literal")


def main():
    source_policy()
    args = sys.argv[1:]
    if args == ["--mutate"]:
        mutate()
    elif args == ["--fault-test"]:
        run(quick=True)
    elif len(args) == 3 and args[0] == "--list":
        key = tuple(map(int, args[1:]))
        need(key in REF, "use --list K N for a classified pair")
        run(selection=key)
    else:
        need(not args, "expected no options, --mutate or --list K N")
        run()


if __name__ == "__main__":
    main()
