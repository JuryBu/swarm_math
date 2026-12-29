"""Exact sorted-chamber H-to-V conversion, unsorted active ranks and barycentric certificates."""
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from functools import lru_cache

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")

C = itertools.combinations


def check(test, msg):
    if not test:
        raise ValueError(msg)


def prim(vec):
    g = math.gcd(*vec) or 1
    return tuple(v // g for v in vec)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def det(a):
    n = len(a)
    if n == 0:
        return 1
    if n == 1:
        return a[0][0]
    if n == 2:
        return a[0][0] * a[1][1] - a[0][1] * a[1][0]
    a, b, c = a
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def chamber(n):
    # y_j weights the step vector with the first j deficits equal to one.
    N = n + 2
    coeff = [(j, max(j - 1, 0), max(j - 2, 0)) for j in range(N + 1)]
    shift = (1, 1, 0)
    slope = (1, 0, 1)
    found = set()
    for s in range(1, 5):
        for supp in C(range(N + 1), s):
            for state in (0, 1, 2):
                free = int(state == 2)
                t0 = int(state == 1)
                dim = s - 1 + free
                for tight in C(range(3), dim):
                    eq = []
                    rhs = []
                    for h in tight:
                        row = [coeff[j][h] - coeff[supp[0]][h] for j in supp[1:]]
                        eq.append(row + ([-slope[h]] if free else []))
                        rhs.append(shift[h] + t0 * slope[h] - coeff[supp[0]][h])
                    den = det(eq)
                    if den == 0:
                        continue
                    sol = [det([r[:i] + [b] + r[i + 1:] for r, b in zip(eq, rhs)]) for i in range(dim)]
                    if den < 0:
                        den, sol = -den, [-u for u in sol]
                    w = sol[:s - 1]
                    w = [den - sum(w)] + w
                    t = sol[-1] if free else t0 * den
                    if min(w) <= 0 or (free and not 0 < t < den):
                        continue
                    vals = [sum(v * coeff[j][h] for v, j in zip(w, supp)) for h in range(3)]
                    if any(vals[i] < den * shift[i] + t * slope[i] for i in range(3)):
                        continue
                    m = [sum(v for v, j in zip(w, supp) if j < i) for i in range(1, N + 1)]
                    found.add(prim([t, den - t] + m))
    return found


def named(n):
    N = n + 2
    out = set()

    def put(a, b, base):
        check(len(base) <= N, "illegal multiplicity count")
        out.add(prim([a, b] + sorted(base + [a + b] * (N - len(base)))))

    for z in range(3, N + 1):
        put(1, 0, [0] * z)
    for z in range(2, N + 1):
        put(0, 1, [0] * z)
    for k in range(2, n + 1):
        for e in (0, 1):
            put(k, 0, [e] + [k - 1] * (k + 1))
    for k in range(2, n + 2):
        put(0, k, [k - 1] * (k + 1))
    for k in range(1, n + 1):
        for e in (0, 1):
            put(k, 1, [e] + [k] * (k + 1))
        put(1, k, [k] * (k + 2))
    return out


@lru_cache(None)
def hrows(n):
    # Direct source H in positive multiplicity coordinates; no chamber walls.
    N = n + 2
    out = [(1, 0) + (0,) * N, (0, 1) + (0,) * N]
    for j in range(N):
        e = tuple(int(j == i) for i in range(N))
        out.append((0, 0) + e)
        out.append((1, 1) + tuple(-v for v in e))
    for r, a, b in ((n + 1, n, n + 1), (N, n, n + 1), (n, n - 1, n), (n + 1, n, n)):
        for subset in C(range(N), r):
            out.append((a, b) + tuple(-int(i in subset) for i in range(N)))
    return tuple(out)


def echelon(rows, length):
    base = {}
    for row in rows:
        r = list(row)
        for j in range(length):
            if not r[j]:
                continue
            if j not in base:
                base[j] = r
                break
            u = base[j]
            v, w = r[j], u[j]
            r = list(prim([w * a - v * b for a, b in zip(r, u)])) if r != u else [0] * length
    return base


def orbit(v):
    m = v[2:]
    val = math.factorial(len(m))
    for x in set(m):
        val //= math.factorial(m.count(x))
    return val


def scan(n):
    ch = chamber(n)
    candidates = named(n)
    vertices = set()
    for v in ch:
        rows = hrows(n)
        sl = [dot(r, v) for r in rows]
        check(min(sl) == 0, "original H infeasible")
        eq = (row for row, d in zip(rows, sl) if not d)
        if len(echelon(eq, len(v))) == len(v) - 1:
            vertices.add(v)
    check(vertices == candidates, "H-to-V mismatch at n=" + str(n))
    return ch, vertices



def direction(base, length):
    # Pick a nonzero primitive element of the null space, by back substitution.
    j = next(i for i in range(length) if i not in base)
    a = [int(i == j) for i in range(length)]
    for j in sorted(base, reverse=True):
        r = base[j]
        b = -dot(r, a)
        a = [v * r[j] for v in a]
        a[j] = b
        a = list(prim(a))
    return a


def decomposition(n, chamber_verts, genuine):
    # All intermediate nodes remain in the fixed total-degree slice. Each child
    # lies on a strictly smaller face. Sort only for memoization AFTER checking the identity.
    seen = set()
    rows = hrows(n)
    digest = hashlib.sha256()
    pairs = 0

    def visit(v):
        nonlocal pairs
        if v in seen:
            return
        seen.add(v)
        if v in genuine:
            return
        slack = [dot(row, v) for row in rows]
        check(min(slack) >= 0, "decomposition parent infeasible")
        live = [row for row, s in zip(rows, slack) if s == 0]
        slice_row = (1, 1) + (0,) * (n + 2)
        base = echelon([slice_row] + live, len(v))
        check(len(base) < len(v), "unlisted decomposition leaf")
        u = direction(base, len(v))
        check(u[0] + u[1] == 0 and any(u), "invalid tangent")
        check(all(dot(row, u) == 0 for row in live), "non-tangent")
        ds = [dot(row, u) for row in rows]
        children = []
        bounds = []
        for sign in (-1, 1):
            opt = None
            for s, q in zip(slack, ds):
                d = -sign * q
                if d > 0 and (opt is None or s * opt[1] < opt[0] * d):
                    opt = (s, d)
            check(opt is not None and opt[0] > 0, "unchopped line")
            c, d = opt
            child = tuple(d * i + sign * c * j for i, j in zip(v, u))
            children.append(child)
            bounds.append(opt)
        (p, q), (a, b) = bounds
        lo, hi = children
        # v = (a*lo + p*hi)/(a*q+p*b); lo,hi are unnormalized integer rays.
        check(all((a * q + p * b) * x == a * y + p * z for x, y, z in zip(v, lo, hi)), "chord identity")
        digest.update((repr((v, u, bounds, children)) + "\n").encode("ascii"))
        pairs += 1
        for child in children:
            child = prim(child[:2] + tuple(sorted(child[2:])))
            visit(child)

    for v in sorted(chamber_verts):
        visit(v)
    return pairs, digest.hexdigest()


def hilbert_test():
    v = (1, 1, 1, 1, 1, 1)
    rows = hrows(2)
    check(all(dot(row, v) >= 0 for row in rows), "hole infeasible")
    c = (1, 1, 0, 1, 1, 2)
    d = (1, 1, 2, 1, 1, 0)
    rays = named(2)
    check(c in rays and d[:2] + tuple(sorted(d[2:])) in rays, "hole endpoints")
    check(all(2 * x == y + z for x, y, z in zip(v, c, d)), "hole midpoint")
    check(v not in rays, "hole is a generator")
    for x in rays:
        for y in rays:
            if (x[0] + y[0], x[1] + y[1]) == v[:2]:
                check(sum(x[2:]) + sum(y[2:]) < 4, "integral hole support bound")


ANCHORS = [(7, 6, 10), (18, 14, 51), (32, 22, 189), (46, 30, 582), (60, 38, 1593), (74, 46, 4030),
           (88, 54, 9658), (102, 62, 22287), (116, 70, 50076), (130, 78, 110397), (144, 86, 240075),
           (158, 94, 516892)]


def main(small=False):
    hilbert_test()
    for n in (range(1, 4) if small else range(1, 13)):
        cc, vv = scan(n)
        counts = len(cc), len(vv), sum(map(orbit, vv))
        check(counts == ANCHORS[n - 1], "count regression")
        count, h = decomposition(n, cc, vv)
        print("n=%d chamber=%d orbits=%d rays=%d splits=%d sha=%s" % ((n,) + counts + (count, h)))


# Each edit targets live mathematical code, not the expected count table.
EDITS = [
    ("max(j - 2, 0)", "max(j - 1, 0)"),
    ("shift = (1, 1, 0)", "shift = (1, 0, 0)"),
    ("slope = (1, 0, 1)", "slope = (1, 1, 1)"),
    ("supp in C(range(N + 1), s)", "supp in C(range(N), s)"),
    ("state in (0, 1, 2)", "state in (0, 1)"),
    ("t0 = int(state == 1)", "t0 = 0"),
    ("row + ([-slope[h]]", "row + ([slope[h]]"),
    ("w = [den - sum(w)] + w", "w = [den + sum(w)] + w"),
    ("if j < i)", "if j <= i)"),
    ("range(3, N + 1)", "range(4, N + 1)"),
    ("range(2, N + 1)", "range(3, N + 1)"),
    ("put(k, 0, [e]", "put(k, 0, [0]"),
    ("range(2, n + 2)", "range(2, n + 1)"),
    ("put(k, 1, [e]", "put(k, 1, [0]"),
    ("put(1, k, [k] * (k + 2))", "put(1, k, [k] * (k + 1))"),
    ("(N, n, n + 1)", "(N, n - 1, n + 1)"),
    ("(n, n - 1, n)", "(n, n, n)"),
    ("== len(v) - 1:", "== len(v) - 2:"),
    ("a[j] = b", "a[j] = -b"),
    ("d = -sign * q", "d = sign * q"),
    ("a * y + p * z", "a * y - p * z"),
]


def mutate():
    with open(__file__, "rb") as f:
        original = f.read().decode("ascii")
    before, after = original.split("\nEDITS =", 1)
    with tempfile.TemporaryDirectory() as td:
        filename = os.path.join(td, "physical.py")
        for i, (old, new) in enumerate(EDITS, 1):
            check(before.count(old) == 1, "ambiguous mutation " + old)
            edit = before.replace(old, new) + "\nEDITS =" + after
            check(len(edit.splitlines()) == len(original.splitlines()), "not single-line")
            with open(filename, "wb") as f:
                f.write(edit.encode("ascii"))
            rr = subprocess.run([sys.executable, "-B", "-S", filename, "--small"],
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            check(rr.returncode != 0 and b"ValueError" in rr.stderr, "surviving/nonmathematical edit " + str(i))
            print("edit %02d rejected" % i)
    print("physical mathematical edits=%d survivors=0" % len(EDITS))


if __name__ == "__main__":
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif sys.argv[1:] in ([], ["--small"]):
        main(bool(sys.argv[1:]))
    else:
        raise SystemExit("usage: python verify_movable_cone.py [--mutate]")
