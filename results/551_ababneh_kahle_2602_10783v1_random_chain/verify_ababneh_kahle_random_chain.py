"""Integer checks for top-dimensional real chain strata; run with -B -S and optionally -O."""
import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class MathFailure(Exception):
    pass


def check(x, label):
    if not x:
        raise MathFailure(label)


def chi(a):
    return sum(a[::2]) - sum(a[1::2])  # M01


def betti(a, r):
    z = (0,) + r + (0,)
    return tuple(x - y - w for x, y, w in zip(a, z, z[1:]))  # M02


def dimension(a, r):
    p = 0
    d = 0
    for i, q in enumerate(r):
        d += q * (a[i] + a[i + 1] - p - q)  # M03
        p = q
    return d


def energy(b):
    return sum(x * x for x in b)  # M04


def local(a, endpoints=True):
    v = (0,) + a + (0,) if endpoints else a
    return all(x + z >= y for x, y, z in zip(v, v[1:], v[2:]))  # M05


def cover(a):
    no, yes = 0, a[0]  # M06
    for x in a[1:]:
        no, yes = yes, x + min(no, yes)  # M07
    return min(no, yes)  # M08


def hall(a, side):
    for p in range(side, len(a), 2):
        for q in range(p, len(a), 2):
            demand = sum(a[p:q + 1:2])  # M09
            capacity = sum(a[p + 1:q:2])  # M10
            if p > 0:
                capacity += a[p - 1]  # M11
            if q + 1 < len(a):
                capacity += a[q + 1]  # M12
            if demand > capacity:  # M13
                return False
    return True


def dp(a):
    # Original dimension recurrence; retain all and only tied parents.
    prev = {0: 0}
    layers = []
    for i in range(len(a) - 1):
        table, links = {}, {}
        for q in range(min(a[i], a[i + 1]) + 1):
            vals = [(v + q * (a[i] + a[i + 1] - p - q), p) for p, v in prev.items() if p + q <= a[i]]  # M14
            top = max(v for v, p in vals)  # M15
            table[q] = top
            links[q] = [p for v, p in vals if v == top]  # M16
        prev = table
        layers.append(links)
    best = max(prev.values())  # M17
    paths = []

    def back(i, q, suffix):
        if i < 0:
            paths.append(suffix)
            return
        for p in layers[i][q]:
            back(i - 1, p, (q,) + suffix)
    for q, v in prev.items():
        if v == best:
            back(len(layers) - 1, q, ())
    return best, sorted(paths)


def unit_moves(a, r):
    b = betti(a, r)
    for p in range(len(r)):
        for sign in (1, -1):
            h = sign
            if h == 1 and b[p] == 0:
                continue
            for q in range(p + 1, len(a)):
                if h == -1 and r[q - 1] == 0:
                    break
                if h < 0 or b[q] > 0:
                    yield 2 - 2 * (sign * b[p] + h * b[q])  # M18
                h = -h


def brute(a):
    ranges = [range(min(x, y) + 1) for x, y in zip(a, a[1:])]
    good = []
    for r in itertools.product(*ranges):
        b = betti(a, r)
        if min(b) < 0:
            continue
        d = dimension(a, r)
        check(energy(a) - energy(b) == 2 * d, "energy identity")
        check(chi(b) == chi(a), "Euler identity")
        good.append((d, r))
    check(bool(good), "nonempty")
    return good


def base_example(k, n):
    return tuple(k * x for x in (1, 1, 2, 1, 1, 2, 1, 1)) + (0,) * (n - 7)  # M19


def predicted(k, n):
    vals = {k // 2, (k + 1) // 2}  # M20
    rows = []
    for u in vals:
        for v in vals:
            rows.append((k - u, u, k, 0, k, v, k - v) + (0,) * (n - 7))  # M21
    return sorted(rows)


def matrices(a, r):
    mats = []
    for i, k in enumerate(r):
        m = [[0] * a[i + 1] for _ in range(a[i])]
        for j in range(k):
            m[j][a[i + 1] - k + j] = 1  # M22
        mats.append(m)
    return mats


def rank(m, width):
    z = [row[:] for row in m]
    h = 0
    for c in range(width):
        piv = next((i for i in range(h, len(z)) if z[i][c] != 0), None)  # M23
        if piv is None:
            continue
        z[piv], z[h] = z[h], z[piv]
        for i in range(h + 1, len(z)):
            s, t = z[h][c], z[i][c]
            z[i] = [s * v - t * w for v, w in zip(z[i], z[h])]  # M24
        h += 1
    return h


def matrix_check(a, r):
    ms = matrices(a, r)
    for i, m in enumerate(ms):
        check(len(m) == a[i] and all(len(row) == a[i + 1] for row in m), "matrix shape")
        check(rank(m, a[i + 1]) == r[i], "matrix rank")
        if i + 1 < len(ms):
            k = ms[i + 1]
            for row in m:
                for j in range(a[i + 2]):
                    check(sum(x * s[j] for x, s in zip(row, k)) == 0, "zero composite")


def prefix_count(progs, val):
    return sum(max(0, min(size, (val - lo) // 2 + 1)) for lo, size in progs)  # M25


def cutoff(progs, take):
    lo = min(x for x, size in progs)
    hi = max(x + 2 * (size - 1) for x, size in progs)  # M26
    while lo < hi:
        mid = (lo + hi) // 2
        if prefix_count(progs, mid) >= take:
            hi = mid
        else:
            lo = mid + 1
    return lo


def trim(progs, take):
    if take == 0:
        return []
    c = cutoff(progs, take)
    pending = take - prefix_count(progs, c - 1)  # M27
    keep = []
    for lo, size in progs:
        z = max(0, min(size, (c - 1 - lo) // 2 + 1))
        if pending and z < size and lo + 2 * z == c:
            z += 1
            pending -= 1
        if z:
            keep.append((lo, z))
    check(sum(z for lo, z in keep) == take, "slope prefix cardinality")
    return keep


def slope_dp(a):
    c0 = 0
    slopes = []
    history = []
    for k in a:
        history.append(slopes)
        prefix = trim(slopes + ([(1, k)] if k else []), k)  # M28
        c0 += sum(z * (lo + z - 1) for lo, z in prefix)  # M29
        slopes = [(-lo - 2 * (z - 1), z) for lo, z in prefix]  # M30
    # Choose one predecessor by stable tie-breaking; endpoints are fixed.
    q = 0
    rev = []
    for i in range(len(a) - 1, -1, -1):
        size = a[i] - q  # M31
        check(size >= 0, "slope predecessor feasible")
        old = history[i]
        if size:
            c = cutoff(old + [(1, size)], size)
            p = min(prefix_count(old, c), size - prefix_count([(1, size)], c - 1))  # M32
        else:
            p = 0
        if i > 0:
            rev.append(p)
        q = p
    check(q == 0, "left endpoint")
    return c0, tuple(reversed(rev))


def test_one(a, check_moves):
    top, rows = dp(a)
    good = brute(a)
    best = max(d for d, r in good)
    targets = sorted(r for d, r in good if d == best)
    check((top, rows) == (best, targets), "rank DP")
    e, r0 = slope_dp(a)
    check(e == energy(a) - 2 * top and r0 in rows, "compressed slope DP")
    mass = cover(a)
    check(mass == max(sum(r) for d, r in good), "weighted cover")
    side = int(chi(a) >= 0)  # M33
    equ = hall(a, side)
    check(equ == (mass == min(sum(a[::2]), sum(a[1::2]))), "Hall blocks")
    for r in rows:
        b = betti(a, r)
        check(sum(r) == mass and (sum(b) == abs(chi(a))) == equ, "homology theorem")
    if len(a) <= 7 and local(a):
        check(equ, "seven vertex lemma")
    if check_moves:
        for d, r in good:
            moves = tuple(unit_moves(a, r))
            check((d == top) == all(v >= 0 for v in moves), "exchange optimality")
            if d == top:
                check((len(rows) == 1) == (0 not in moves), "uniqueness")
    return len(good)


def examples():
    check(chi((3, 1, 4)) == 6, "Euler sign")
    check(betti((4, 5, 4), (2, 3)) == (2, 0, 1), "Betti units")
    check(local((1, 1, 2, 1)) and not local((2, 1, 1, 2)), "border")
    check(local((2, 1, 1, 2), False), "interior")
    check(rank([[1, 2], [2, 4]], 2) == 1, "dependent rows")
    check(rank([[0, 1], [2, 0]], 2) == 2, "row swap")
    for a in [(0,), (8,), (0, 0), (3, 2), (3, 8, 3), (9, 1, 1), (1, 1, 9), (1, 1, 1),
              (2, 1, 1, 2), (1, 2, 1, 0, 2), (4, 0, 0, 3), (0, 2, 2, 2, 0),
              (0, 2, 1, 1, 2, 0), (2, 1, 2, 1, 0, 1, 0), (1, 0, 1, 2, 0, 2, 1)]:
        test_one(a, True)
    for n in (7, 8, 10, 15):
        for k in (1, 2, 3, 6):
            a = base_example(k, n)
            check(len(a) == n + 1 and sum(a) == 10 * k and chi(a) == 0 and local(a), "growing family")
            top, rows = dp(a)
            check(top == 7 * k * k - (k // 2) ** 2 - ((k + 1) // 2) ** 2, "family dimension")
            check(rows == predicted(k, n), "all family ranks")
            check(len(rows) == (4 if k % 2 else 1), "family multiplicity")
            check(not hall(a, 0) and not hall(a, 1), "both obstructions")
            for r in rows:
                b = betti(a, r)
                check(sum(b) == 2 * k and sum(b[::2]) == k, "family excess")
                matrix_check(a, r)
    for t in (1, 2, 4, 8):
        a = ((1, 1, 2, 1, 1, 2, 1, 1, 0) * t)[:-1]
        check(local(a) and sum(a) - 2 * cover(a) == 2 * t, "bounded capacity growth")
    check(len(brute(base_example(1, 7))) == 45, "base strata")
    top, rows = dp((2, 1, 1, 2))
    check(top == 4 and rows == [(1, 0, 1)], "interior-only minimal example")
    # Truly enormous capacities without expanding slopes.
    huge = 10 ** 80 + 1
    a = base_example(huge, 63)
    e, witness = slope_dp(a)
    check(witness in predicted(huge, 63) and energy(betti(a, witness)) == e, "binary size")


def sweep():
    cases = states = 0
    for size in range(1, 9):
        for a in itertools.product(range(3 if size <= 7 else 2), repeat=size):
            states += test_one(a, size <= 5)
            cases += 1
    return cases, states


CHANGES = {
    1: (" - ", " + "), 2: (" - w", " + w"), 3: (" - p", " + p"), 4: ("x * x", "x"),
    5: (">= y", "> y"), 6: ("a[0]", "a[0] + 1"), 7: ("min(", "max("), 8: ("min(", "max("),
    9: ("q + 1", "q"), 10: ("p + 1", "p"), 11: ("a[p - 1]", "0"), 12: ("a[q + 1]", "0"),
    13: ("> capacity", ">= capacity"), 14: (" - q)", " + q)"), 15: ("max(", "min("),
    16: ("v == top", "v <= top"), 17: ("max(", "min("), 18: ("2 - 2", "0 - 2"),
    19: ("1, 1, 2", "1, 1, 1"), 20: ("(k + 1)", "(k + 0)"), 21: ("u, k, 0", "u, k, 1"),
    22: ("= 1", "= 0"), 23: ("!= 0", "== 0"), 24: (" - t", " + t"),
    25: ("// 2 + 1", "// 2 + 2"), 26: ("2 * (size", "0 * (size"),
    27: ("c - 1", "c"), 28: ("[(1, k)]", "[(2, k)]"), 29: ("lo + z - 1", "lo + z"),
    30: ("-lo - 2", "-lo + 2"), 31: (" - q", " + q"), 32: ("min(", "max("),
    33: (">= 0", "< 0"),
}
EXTRA = [(3, (" - q)", " + q)")), (18, ("+ h *", "- h *")), (29, ("z * (lo", "z + (lo")),
         (8, ("min(no, yes)", "no")), (14, (" - p", " + p"))]


def mode():
    return tuple(map(int, (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)))


def mutation_test(src):
    changes = list(CHANGES.items()) + EXTRA
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp, "physical.py")
        for i, (marker, (old, new)) in enumerate(changes):
            lines = src.splitlines(True)
            match = [j for j, line in enumerate(lines) if line.rstrip().endswith("# M%02d" % marker)]
            if len(match) != 1 or old not in lines[match[0]]:
                raise RuntimeError("bad site %d" % i)
            j = match[0]
            lines[j] = lines[j].replace(old, new, 1)
            path.write_bytes("".join(lines).encode("ascii"))
            cmd = [sys.executable] + flags + [str(path), "--child", str(sys.flags.optimize)]
            cp = subprocess.run(cmd, capture_output=True, timeout=40)
            expected = ("MATH_FAIL %d%d%d " % mode()).encode("ascii")
            if cp.returncode != 71 or cp.stderr or not cp.stdout.startswith(expected):
                raise RuntimeError("mutation %d (site %d) not mathematically killed: %r" % (i + 1, marker, cp))
    return len(changes)


def main():
    if mode()[:2] != (1, 1) or mode()[2] not in (0, 1):
        raise RuntimeError("use -B -S and optionally -O")
    child = len(sys.argv) == 3 and sys.argv[1] == "--child"
    if child and mode() != (1, 1, int(sys.argv[2])):
        raise RuntimeError("child flag mismatch")
    try:
        examples()
        if child:
            for a in itertools.product(range(3), repeat=4):
                test_one(a, True)
            print("SURVIVED")
            return 0
        cases, states = sweep()
    except MathFailure as err:
        print("MATH_FAIL %d%d%d %s" % (*mode(), err))
        return 71
    data = pathlib.Path(__file__).read_bytes()
    src = data.decode("ascii")
    if b"\r" in data or not data.endswith(b"\n") or max(map(len, src.splitlines())) > 115:
        raise RuntimeError("text envelope")
    if src.startswith("#!") or ("bit_" + "count") in src:
        raise RuntimeError("source envelope")
    for x in ast.walk(ast.parse(src)):
        if isinstance(x, (ast.Div, ast.Assert)) or isinstance(x, ast.Constant) and isinstance(x.value, float):
            raise RuntimeError("noninteger code")
    k = mutation_test(src)
    print("PASS vectors=%d strata=%d (exhaustive validation, not a proof of minimality)" % (cases, states))
    print("n_min=7; interior_only=3; top_dimension=6; four_top_strata; scaled_family_and_matrices=PASS")
    print("weighted_cover, interval_Hall, conformal_exchanges, compressed_slope_DP=PASS")
    print("physical_mutants=%d/%d; inherited_parent_flags_verified" % (k, k))
    return 0


if __name__ == "__main__":
    sys.exit(main())
