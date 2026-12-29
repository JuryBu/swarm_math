"""Independent finite checks; no manuscript source code or non-stdlib dependency."""
import itertools as it
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Disproof(Exception):
    pass


def need(truth, label):
    if not truth:
        raise Disproof(label)


def cut(n, a, b):
    k = len(a)
    hits = 0
    for j in range(n):
        hits += (j in a) + (j in b)  # M01
        if hits >= k:
            left = set(range(j + (hits == k)))  # M02
            right = set(range(j + 1, n))  # M03
            pivot = {j} if hits > k else set()  # M04
            return left, right, pivot
    raise Disproof("cut not reached")


def two_sides(f, b, i):
    u = [0 if j in b and j in i else x for j, x in enumerate(f)]  # M05
    v = [-x if j in b and j in i else 0 for j, x in enumerate(f)]  # M06
    return u, v


def greedy(f, a):
    return not a or min(abs(f[j]) for j in a) >= max([0] + [abs(x) for j, x in enumerate(f) if j not in a])


def sweep():
    pivots = exact = splits = 0
    for n in range(1, 8):
        base = set(range(n))
        for k in range(1, n + 1):
            sets = list(map(set, it.combinations(range(n), k)))
            for a, b in it.product(sets, repeat=2):
                i, j, p = cut(n, a, b)
                need(i | j | p == base and not (i & j or p & (i | j)), "partition")
                need(p <= (a & b) and len(p) <= 1, "pivot membership")
                need(len(a & i) == len(b & j) and len(a & j) == len(b & i), "cross balance")
                pivots += bool(p)
                exact += not p
                f = [F((-1) ** x * (5 if x in b else 2), 3) for x in range(n)]
                for left, right in [(i, j), (j, i)]:
                    sel = b & right
                    t = min(map(lambda x: abs(f[x]), b))
                    v = [(-1) ** x * t if x in a & left else 0 for x in range(n)]
                    u = [v[x] + (f[x] if x in right else 0) for x in range(n)]
                    need(greedy(u, sel) and sum(bool(x) for x in v) == len(sel), "signed test")
                    need(all(x - y == (f[h] if h in right else 0) for h, (x, y) in enumerate(zip(u, v))),
                         "opposite residual")
            if k % 2:
                continue
            for b in sets:
                i = set(range(sorted(b)[k // 2 - 1] + 1))
                for left in (i, base - i):
                    for tie in (True, False):
                        f = [F((-1) ** h * (11 if h in b or tie else 7), 5) for h in range(n)]
                        u, v = two_sides(f, b, left)
                        sel = b - left
                        need(greedy(u, sel) and sum(bool(x) for x in v) == len(sel), "split greedy")
                        need([x - y for x, y in zip(u, v)] == f, "split identity")
                        for m in (k, n + 2):
                            fresh = m - len(sel)  # M07
                            up = u + [5] * fresh
                            vp = v + [5] * fresh  # M08
                            g = sel | set(range(n, n + fresh))
                            need(len(g) == m and greedy(up, g) and g.isdisjoint(left), "exact padding")
                            need(len([x for x in vp if x]) <= m, "candidate size")
                            need([x - y for x, y in zip(up, vp)] == f + [0] * fresh, "unchanged error")
                            splits += 1
    return exact, pivots, splits


def sizes(k, d):
    r = 2 * (2 * d) ** k  # M09
    n = r * r  # M10
    return r, n, d + n  # M11


def ratio(k, d, s):
    a, b = s.numerator, s.denominator
    r, n, _ = sizes(k, d)
    top = r ** (2 * b - a)  # M12
    den = d ** (2 * b + a)  # M13
    return F(top, den)


def asymptotic():
    need(sizes(1, 1) == (4, 16, 17) and sizes(2, 17) == (2312, 5345344, 5345361), "recursion")
    for s in [F(0), F(1), F(5, 3), F(7, 4), F(35, 18), F(199, 100)]:
        a, b = s.numerator, s.denominator
        gap = 2 * b - a
        for k in [1, 2, 3, (2 * b + a) // gap + 1]:
            d = 1 if k == 1 else 17
            r, _, _ = sizes(k, d)
            lhs = ratio(k, d, s)
            need(lhs == F(r * r, d * d) ** b * F(1, d * r) ** a, "ratio factorization")
            step = k * gap - (2 * b + a)  # M14
            need(lhs == F(2) ** ((k + 1) * gap) * F(d) ** step, "exponent")
            if k * gap > 2 * b + a:
                need(lhs >= 2 ** ((k + 1) * gap), "unbounded geometric certificate")


# Rows below compress equal coefficients: (block, multiplicity, in A, in B, f_i, z_i).
# Zero rows absent. Each block has its own starting index and tail cap.
def seminorms(rows, values, specs):
    mx = max([0] + list(map(abs, values)))  # M15
    qs, ds = [], []
    for j, (d, r) in enumerate(specs):
        total = sum(v * row[1] for row, v in zip(rows, values) if row[0] == j)  # M16
        qs.append(F(abs(total), d))  # M17
        remaining = r
        tail = sorted([(abs(v), row[1]) for row, v in zip(rows, values) if row[0] > j], reverse=True)  # M18
        reward = 0
        for v, count in tail:
            take = min(remaining, count)  # M19
            reward += take * v  # M20
            remaining -= take
        ds.append(F(reward, d))  # M21
    return mx, qs, ds


def oracle(rows, values, specs):
    # Layer-cake formula for the sum of the largest R magnitudes, not a second sort-and-truncate.
    result = [max(map(abs, values))]
    for j, (d, r) in enumerate(specs):
        q = abs(sum(F(row[1], d) * v for row, v in zip(rows, values) if row[0] == j))
        tail = [(row[1], abs(v)) for row, v in zip(rows, values) if row[0] > j]
        levels = sorted(set([0] + [x for _, x in tail]))
        area = sum((b - a) * min(r, sum(n for n, x in tail if x >= b)) for a, b in zip(levels, levels[1:]))
        result.extend((q, F(area, d)))
    mx, qs, ds = seminorms(rows, values, specs)
    need(result[0] == mx and result[1::2] == qs and result[2::2] == ds, "independent seminorms")
    return max(result)


def kind(r, R, d, h):
    if r <= 2 * R + d:  # M22
        return 1
    if h >= R:  # M23
        return 2
    return 3


def repair(rows, f, z, active, R, d):
    r = sum(n for j, n, a, b, x, y in rows if a and not b)  # M24
    h = sum(n for j, n, a, b, x, y in rows if a and j == active)  # M25
    t = min(abs(x) for row, x in zip(rows, f) if row[2])  # M26
    S = sum(row[1] * x for row, x in zip(rows, f) if row[0] == active and not row[2])  # M27
    branch = kind(r, R, d, h)
    w = []
    for row, x, y in zip(rows, f, z):
        j, n, a, b, _, _ = row
        val = x if b and not a else y  # M28
        if branch > 1 and j == active:  # M29
            if not a:
                val = x
            elif branch == 2:
                val = F(-S, h)  # M30
            else:
                val = 0  # M31
        w.append(val)
    return r, h, t, branch, w


def makecase(k, M, r, h):
    R, N, dnext = sizes(k + 1, 1 if k == 0 else 17)
    ac = min(h, M - r)
    ar = h - ac
    slots = N - h
    br = min(r, slots)
    seq = [(k, ac, 1, 1, 31, -2), (k, ar, 1, 0, -3, -3), (k, br, 0, 1, 2, -1),
           (k, slots - br, 0, 0, 1, 1), (k + 1, M - r - ac, 1, 1, -17, 3),
           (k + 1, r - ar, 1, 0, 3, 3), (k + 2, r - br, 0, 1, -1, 1),
           (k + 2, 1, 0, 0, -1, -1)]
    if k:
        seq.append((0, 1, 0, 0, -2, -2))
    return [row for row in seq if row[1]]


def cases():
    specs = [(1, 4), (17, 2312)]
    specs.append((5345361, sizes(3, 5345361)[0]))
    cases_seen = []
    for k, (d, R) in enumerate(specs[:2]):
        N = R * R
        for M in (N, N + 1):
            for r, h in [(1, M - 2), (2 * R + d, R), (M, R), (M, R - 1), (M - 1, 0), (M, 1)]:
                rows = makecase(k, M, r, h)
                f, z = [row[4] for row in rows], [row[5] for row in rows]
                base = oracle(rows, z, specs)
                f, z = [F(x, base) for x in f], [F(x, base) for x in z]
                need(oracle(rows, z, specs) == 1, "z normalization")
                need(sum(v[1] for v in rows if v[2]) == M and sum(v[1] for v in rows if v[3]) == M, "orders")
                rr, hh, t, branch, w = repair(rows, f, z, k, R, d)
                need((rr, hh) == (r, h), "packet count")
                need(t == min(abs(x) for row, x in zip(rows, f) if row[2]), "threshold")
                need(max(abs(x) for row, x in zip(rows, f) if not row[2]) <= t <= 1, "greedy")
                need(branch == (1 if r < 2 * R + d + 1 else 2 if h > R - 1 else 3), "case boundary")
                need(all(row[2] or x == y for row, x, y in zip(rows, w, f)), "true residual")
                need(all(row[3] or x == y for row, x, y in zip(rows, f, z)), "true competitor")
                q = lambda j: seminorms(rows, w, specs)[1][j]
                for row, v, old, x in zip(rows, w, z, f):
                    if row[0] != k or branch == 1:
                        need(v == (x if not row[2] else old), "outside rule")
                        need(abs(v) <= 1 and abs(v - old) <= 2, "outside bound")
                    elif branch == 3 and row[2]:
                        need(v == 0, "third branch zero")
                if branch == 1:
                    need(q(k) <= 1 + F(2 * r, d) <= 7 * R, "few edits")
                if branch == 2:
                    need(q(k) == 0 and max(map(abs, w)) <= R, "balanced")
                if branch == 3:
                    count = sum(row[1] for row in rows if row[2] and not row[3] and row[0] > k)
                    need(count > R and F(R * t, d) <= seminorms(rows, z, specs)[2][k] <= 1, "tail threshold")
                    need(q(k) <= F(N * t, d) <= R, "small threshold")
                norm = oracle(rows, w, specs)
                mx, qs, ds = seminorms(rows, w, specs)
                need(mx <= R and ds[k] <= F(R, d) and norm <= 7 * d * R, "global upper")
                for j in range(len(specs)):
                    if j < k:
                        need(qs[j] <= d and ds[j] <= d * R, "earlier")
                    if j > k:
                        _, oq, od = seminorms(rows, z, specs)
                        delta = F(2 * M, specs[j][0])
                        need(qs[j] <= oq[j] + delta and ds[j] <= od[j] + delta and delta <= 2, "later")
                cases_seen.append(branch)
    return [cases_seen.count(b) for b in (1, 2, 3)]


def calibration():
    for R in (2, 4, 8):
        N = R * R
        rows = [(0, N // 2), (0, N // 2), (1, N)]
        spec = [(1, R)]
        for a in (F(1, 2), F(9, 10), F(999, 1000)):
            need(oracle(rows, [1, -1, 0], spec) == 1, "calibration competitor")
            need(oracle(rows, [1, 0, 0], spec) == N // 2, "positive half")
            need(oracle(rows, [1, 1, 0], spec) == N, "signed comparison")
            need(oracle(rows, [0, 0, a], spec) == a * R, "attained fit")
            for v in (-9, 0, 13):
                need(oracle(rows, [v, -v, a], spec) >= a * R, "unchanged tail")


def ties_and_blocks():
    # Compare natural selection after an admissible perturbation to every tied support.
    f = [-2, 2, -2, 2, 1, 0]
    for sel in it.combinations(range(4), 3):
        h = [x + (1 if x >= 0 else -1) * F(1, 17) if j in sel else x for j, x in enumerate(f)]
        order = sorted(range(len(h)), key=lambda j: (-abs(h[j]), j))
        need(set(order[:3]) == set(sel), "forced tie")
        small = min(sel, key=lambda j: abs(f[j]))
        need(greedy(f, set(sel) - {small}), "odd deletion")
    z = [7, 0, -2, 0]
    need(all(z[j] == 0 for j in set(range(4)) - {0, 1, 2}), "zero threshold residual")
    # Both real witness blocks in the actual recursion; later absent coordinates cost zero.
    specs = [(1, 4), (17, 2312)]
    for k, (d, r) in enumerate(specs):
        n = r * r
        rows = [(k, n // 2), (k, n // 2)]
        vn = oracle(rows, [1, -1], specs)
        gp = oracle(rows, [1, 0], specs)
        lam = oracle(rows, [1, 1], specs)
        need(vn == (1 if k == 0 else 4) and vn <= d, "balanced witness")
        need(gp == F(n, 2 * d) and lam == F(n, d), "block signed tests")
        need(F(gp, vn) >= F(n, 2 * d * d) and F(lam, vn) >= F(n, d * d), "lacunary ratios")


def ordinary():
    ties_and_blocks()
    asymptotic()
    calibration()
    for (r, h), b in [((9, 3), 1), ((10, 3), 3), ((10, 4), 2)]:
        need(kind(r, 4, 1, h) == b, "boundary")
    c = cases()
    e, p, s = sweep()
    print("PASS exact-cuts=%d pivot-cuts=%d split-paddings=%d cases=%s" % (e, p, s, c))


MUT = [
    ("(j in a) + (j in b)", "(j in a) or (j in b)"),
    ("j + (hits == k)", "j"),
    ("j + 1, n", "j, n"),
    ("hits > k", "hits >= k"),
    ("j in b and j in i", "j in b or j in i"),
    ("-x if", "x if"),
    ("m - len(sel)", "m - len(sel) + 1"),
    ("[5] * fresh", "[4] * fresh"),
    ("2 * (2 * d)", "2 * (3 * d)"),
    ("r * r", "r + r"),
    ("d + n", "d + n + 1"),
    ("2 * b - a", "2 * b + a"),
    ("2 * b + a", "2 * b - a"),
    ("k * gap -", "k * gap +"),
    ("max(", "min("),
    ("row[0] == j", "row[0] != j"),
    ("abs(total)", "total"),
    ("row[0] > j", "row[0] >= j"),
    ("min(remaining, count)", "max(remaining, count)"),
    ("take * v", "count * v"),
    ("F(reward, d)", "F(reward, d + 1)"),
    ("r <=", "r <"),
    ("h >=", "h >"),
    ("a and not b", "a"),
    ("a and j == active", "a and j != active"),
    ("min(", "max("),
    ("not row[2]", "row[2]"),
    ("b and not a", "b and a"),
    ("j == active", "j != active"),
    ("-S, h", "S, h"),
    ("val = 0", "val = t"),
]


def mutate():
    raw = Path(__file__).read_bytes().decode("ascii").splitlines()
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath("candidate.py")
        cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(path)]
        for j, (old, new) in enumerate(MUT, 1):
            indices = [i for i, line in enumerate(raw) if line.endswith("# M%02d" % j)]
            need(len(indices) == 1 and old in raw[indices[0]], "mutation site")
            lines = list(raw)
            i = indices[0]
            lines[i] = lines[i].replace(old, new, 1)
            path.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            need(res.returncode == 1 and res.stdout.startswith(b"FAIL ") and not res.stderr, "survivor %02d" % j)
            killed += 1
    print("PASS physical-mutants=%d clean-math-failures=%d" % (len(MUT), killed))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif not sys.argv[1:]:
            ordinary()
        else:
            raise Disproof("CLI")
    except Disproof as exc:
        print("FAIL " + str(exc))
        sys.exit(1)
