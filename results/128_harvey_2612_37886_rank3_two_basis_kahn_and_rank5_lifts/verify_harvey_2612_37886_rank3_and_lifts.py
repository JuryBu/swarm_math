from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
import os
import pathlib
import subprocess
import sys
import tempfile


def ck(v, msg):
    if not v:
        raise ValueError(msg)


def mask(s):
    return sum(1 << i for i in s)


def bits(z):
    return [i for i in range(z.bit_length()) if (z >> i) & 1]


def spanning(edges, n):
    trees = set()
    for s in combinations(range(len(edges)), n - 1):
        seen = {0}
        while True:
            v = seen.copy()
            for k in s:
                a, b = edges[k]
                if a in seen or b in seen:
                    v.update((a, b))
            if v == seen:
                break
            seen = v
        if len(seen) == n:
            trees.add(mask(s))
    return trees


def permask(z, p):
    return mask(p[i] for i in bits(z))


def classify():
    tris = [mask(s) for s in combinations(range(6), 3)]
    A, B = 7, 56
    mids = [t for t in tris if t not in (A, B)]
    nc = 1 << len(mids)
    allc = (1 << nc) - 1
    columns = {A: allc, B: allc}
    for j, t in enumerate(mids):
        w = 1 << j
        columns[t] = divmod(allc, (1 << w) + 1)[0] << w
    alive = allc
    for a, b in product(tris, repeat=2):
        for i in bits(a & ~b):
            witnesses = 0
            for j in bits(b & ~a):
                witnesses |= columns[a ^ (1 << i) ^ (1 << j)]
            alive &= ~(columns[a] & columns[b] & ~witnesses)
    fam = []
    while alive:
        t = alive & -alive
        h = t.bit_length() - 1
        fam.append(frozenset([A, B] + [mids[i] for i in bits(h)]))
        alive ^= t
    failures = []
    nums = Counter()
    for f in fam:
        h = {(i, j) for i in bits(A) for j in bits(B)
             if A ^ (1 << i) ^ (1 << j) in f and B ^ (1 << i) ^ (1 << j) in f}
        perms = [p for p in permutations(bits(B)) if all((i, p[i]) in h for i in bits(A))]
        if perms:
            p = perms[0]
            ck(all(mask(p[i] if (k >> i) & 1 else i for i in bits(A)) in f for k in range(8)), "mixed triple")
        else:
            failures.append(f)
            nums[len(f)] += 1
    edges = [(0, 1), (1, 2), (2, 3), (0, 3), (0, 2), (1, 3)]
    graphic = spanning(edges, 4)
    orbit = {frozenset(permask(t, p) for t in graphic) for p in permutations(range(6))}
    ck(set(failures) <= orbit and len(fam) == 487 and len(failures) == 18 and nums == {16: 18},
       "matroid classification")
    paired = {frozenset(permask(t, p) for t in graphic)
              for a in permutations(bits(A)) for b in permutations(bits(B)) for p in [a + b]}
    ck(set(failures) == paired, "marked pair orbit")
    bad = [k for k in range(8) if mask(i + 3 if k & (1 << i) else i for i in range(3)) not in graphic]
    ck(bad == [3], "single bad transversal")
    return graphic, len(fam), len(failures), len(orbit)


def choices(grid, trees):
    n = len(grid)

    def verify(ans):
        return (all(mask(row) in trees and len(set(row)) == n for row in list(ans) + list(zip(*ans)))
                and all(grid[i][j] & (1 << ans[i][j]) for i in range(n) for j in range(n)))

    subsets = {0}
    for z in trees:
        t = z
        while t:
            subsets.add(t)
            t = (t - 1) & z

    @lru_cache(None)
    def rows(allow):
        arr = []

        def gen(cur, m):
            if len(cur) == n:
                arr.append(cur)
                return
            for v in bits(allow[len(cur)] & ~m):
                h = m | (1 << v)
                if h in subsets:
                    gen(cur + (v,), h)

        gen((), 0)
        return arr

    failed = set()

    def search(i, cols):
        if i == n:
            return ()
        key = i, tuple(sorted((tuple(row[j] for row in grid[i:]), cols[j]) for j in range(n)))
        if key in failed:
            return None
        for row in rows(grid[i]):
            q = tuple(c | (1 << j) for c, j in zip(cols, row))
            if any((c & (1 << v)) or t not in subsets for c, v, t in zip(cols, row, q)):
                continue
            r = search(i + 1, q)
            if r is not None:
                return (row,) + r
        failed.add(key)
        return None

    ans = search(0, (0,) * n)
    if ans is not None:
        ck(verify(ans), "invalid witness")
    return ans


def rankthree(graphic):
    latin = list(permutations(range(3)))
    ls = [p for p in product(latin, repeat=3) if all(len(set(c)) == 3 for c in zip(*p))]
    ck(len(ls) == 12, "Latin squares")
    fail = []
    whole = []
    for k in range(512):
        grid = tuple(tuple(56 if k & (1 << (3 * i + j)) else 7 for j in range(3)) for i in range(3))
        good = False
        for L in ls:
            a = tuple(tuple(L[i][j] + (3 if grid[i][j] == 56 else 0) for j in range(3)) for i in range(3))
            if all(mask(row) in graphic for row in list(a) + list(zip(*a))):
                good = True
                break
        b = choices(grid, graphic)
        ck(b is not None, "three by three exhaustive")
        if not good:
            fail.append(k)
            if k == 504:
                whole = b
    ck(whole and fail == [63, 219, 365, 438, 455, 504], "Latin exceptional patterns")
    return fail


def fourlift():
    wheel = [(0, i + 1) for i in range(4)] + [(i + 1, (i + 1) % 4 + 1) for i in range(4)]
    w = spanning(wheel, 5)
    raw = [[mask([c, c + 2, 4 + r, 6 + r]) for c in range(2)] for r in range(2)]

    def grid(n, a, b, forms):
        return tuple(tuple(forms[int(i >= a)][int(j >= b)] for j in range(n)) for i in range(n))

    ck(all(z in w for row in raw for z in row) and len(w) == 45, "wheel")
    ck(choices(grid(4, 1, 1, raw), w) is None, "W4 negative")
    cc = [[z | 256 for z in row] for row in raw]
    direct = {z | 256 for z in w}
    subdiv = wheel[:]
    subdiv[4] = (1, 5)
    subdiv.append((5, 2))
    gg = spanning(subdiv, 6)
    G = [[z | 256 for z in row] for row in raw]
    hh = spanning(wheel + [(0, 5), (5, 1)], 6)
    H = [[(z ^ 1) | 768 if z & 1 else z | 512 for z in row] for row in raw]
    ck(len(gg) == 66 and len(hh) == 111, "lift tree counts")
    counts = []
    for lab, bases, forms in (("coloop", direct, cc), ("rim", gg, G), ("split", hh, H)):
        ck(all(z in bases for row in forms for z in row), "lift input basis")
        found = 0
        for a, b in product(range(1, 5), repeat=2):
            data = (
                "8134605187237585781378531", "0246820587578137813585371",
                "0284620587570187825385731", "0246820785578017825385027",
                "0346821684578137813585371", "0246820684578137813585371",
                "0246820684578137823585071", "0248620864570287825385701",
                "0346821684841365837175813", "0246820684468137813585371",
                "0246820684468137823585071", "0246820684480267580187253",
                "0346821684468136834187135", "0246820684481368634175813",
                "0246820684480368624175813", "0248620864486038624175028",
            )[4 * a + b - 5]
            wt = [int(v) for v in data]
            if lab == "split":
                wt = [9 if v == 8 else 8 if v == 0 else v for v in wt]
            s = tuple(tuple(wt[5 * i:5 * i + 5]) for i in range(5))
            g = grid(5, a, b, forms)
            ck(all(g[i][j] & (1 << s[i][j]) for i in range(5) for j in range(5)), "cell not in list")
            ck(all(len(set(v)) == 5 and mask(v) in bases for v in list(s) + list(zip(*s))),
               "missing rank five certificate")
            found += 1
        counts.append((lab, len(bases), found))
    return counts


NEGATIVE = (
    ("1 << i for i in s", "2 << i for i in s"),
    ("(z >> i) & 1", "(z >> i) & 2"),
    ("if a in seen or b in seen:", "if a in seen and b in seen:"),
    ("if len(seen) == n:", "if len(seen) == n - 1:"),
    ("p[i] for i in bits(z)", "i for i in bits(z)"),
    ("a ^ (1 << i) ^ (1 << j)", "a ^ (1 << i)"),
    ("allow[len(cur)] & ~m", "allow[len(cur)]"),
    ("if k == 504:", "if k == 999:"),
    ("subdiv[4] = (1, 5)", "subdiv[4] = (0, 5)"),
    ("(z ^ 1) | 768 if z & 1", "(z ^ 1) | 512 if z & 1"),
)


def probe():
    ck(mask([0, 3]) == 9 and bits(9) == [0, 3], "bits")
    ck(permask(5, (2, 0, 1)) == 6, "perm")
    ck(spanning([(0, 1), (1, 2), (0, 2)], 3) == {3, 5, 6}, "tree")
    t3 = spanning([(0, 1), (1, 2), (0, 2)], 3)
    ck(choices(((7, 7), (7, 7)), t3) is not None, "small choices")
    w4 = [(0, i + 1) for i in range(4)] + [(i + 1, (i + 1) % 4 + 1) for i in range(4)]
    sub = w4[:]
    sub[4] = (1, 5)
    sub.append((5, 2))
    ck(len(spanning(sub, 6)) == 66, "rim trees")
    raw_z = mask([0, 2, 4, 6])
    ck(((raw_z ^ 1) | 768 if raw_z & 1 else raw_z | 512) == (raw_z ^ 1) | 768, "split bit")
    a, i, j = 7, 0, 3
    ck((a ^ (1 << i) ^ (1 << j)) == 14, "exchange xor")
    ck(choices(((3, 3), (3, 3)), {3}) is not None and choices(((1, 1), (1, 1)), {1}) is None, "distinct row")
    graphic, nfam, nfail, norb = classify()
    ck(nfam == 487 and nfail == 18 and norb == 30, "classify probe")
    ck(len(rankthree(graphic)) == 6, "rank3 probe")
    fourlift()


def controls():
    me = pathlib.Path(__file__).read_bytes()
    ck(all(n < 128 and n not in (47, 92) for n in me), "byte profile")
    src = me.decode("ascii")
    cut = chr(10) + "NEGATIVE ="
    pre, sep, post = src.partition(cut)
    ck(sep, "mutation section")
    with tempfile.TemporaryDirectory() as td:
        for k, (old, new) in enumerate(NEGATIVE):
            ck(pre.count(old) == 1, "mutation site " + str(k))
            p = pathlib.Path(td).joinpath("m" + str(k) + ".py")
            p.write_bytes((pre.replace(old, new) + sep + post).encode("ascii"))
            cli = [sys.executable, "-B", "-S"]
            if not __debug__:
                cli.append("-O")
            cli.extend([str(p), "probe"])
            r = subprocess.run(cli, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                               env=dict(os.environ, PYTHONUTF8="0"), timeout=30)
            ck(r.returncode == 17 and r.stdout == b"" and r.stderr == b"SEMANTIC" + bytes([10]),
               "survival " + str(k) + " " + str(r.returncode))
    return len(NEGATIVE)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if sys.argv[1:] == ["probe"]:
        try:
            probe()
        except (ValueError, ZeroDivisionError, IndexError, KeyError, TypeError):
            print("SEMANTIC", file=sys.stderr)
            sys.exit(17)
        return
    graphic, nfam, nfail, norb = classify()
    exc = rankthree(graphic)
    lifts = fourlift()
    killed = controls()
    print("PASS: HARVEY_2612_37886 MATROIDS=" + str((nfam, nfail, norb)) +
          " K4_512_NONLATIN=" + str(len(exc)) +
          " LIFTS=" + str(lifts) +
          " MUTATIONS=" + str(killed) + "_KILLED")


if __name__ == "__main__":
    main()
