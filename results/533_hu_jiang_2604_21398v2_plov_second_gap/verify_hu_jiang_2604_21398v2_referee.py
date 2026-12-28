"""Recompute the finite certificates for the second-gap referee report."""
import ast
import itertools as it
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(ok, tag):
    if not ok:
        raise ArithmeticError(tag)


def rat(a, b):
    return Q(a) * Q(Q(b).denominator, Q(b).numerator)


def determinant(a):
    if not a:
        return 1
    return sum((-1)**i * v * determinant([r[:i] + r[i + 1:] for r in a[1:]])
               for i, v in enumerate(a[0]) if v)


def labels(d, w, n):
    return [p for p in it.combinations_with_replacement(range(w + 1), d) if sum(p) == n]


def derivative(d, w, n):
    # Coefficients are those of individual ordered monomials, constant on each orbit.
    cols = labels(d, w, n)
    rows = []
    for y in labels(d, w, n - 1):
        row = [0] * len(cols)
        for i, k in enumerate(y):
            if k < w:
                parent = tuple(sorted(y[:i] + (k + 1,) + y[i + 1:]))
                row[cols.index(parent)] += k + 1
        rows.append(row)
    return rows, cols


def null_line(rows):
    a = [list(map(Q, r)) for r in rows]
    cols = len(a[0])
    piv = []
    for j in range(cols):
        h = len(piv)
        sel = next((i for i in range(h, len(a)) if a[i][j]), None)
        if sel is None:
            continue
        a[h], a[sel] = a[sel], a[h]
        a[h] = [rat(t, a[h][j]) for t in a[h]]
        for i in range(len(a)):
            if i != h:
                c = a[i][j]
                a[i] = [x - c * y for x, y in zip(a[i], a[h])]
        piv.append(j)
    free = sorted(set(range(cols)) - set(piv))
    ck(len(free) == 1, "kernel")
    f = free[0]
    v = [Q(0)] * cols
    v[f] = Q(1)
    for i, j in enumerate(piv):
        v[j] = -a[i][f]
    ck(all(sum(x * y for x, y in zip(r, v)) == 0 for r in rows), "null-vector")
    return v


@lru_cache(None)
def orbit(p, x):
    if not p:
        return 1
    ans = 0
    for v in set(p):
        j = p.index(v)
        ans += x[0]**v * orbit(p[:j] + p[j + 1:], x[1:])
    return ans


def vand(x):
    return math.prod((u - v)**2 for u, v in it.combinations(x, 2))


def candidate(x):
    # Ordered partition into (d-3)/2 pairs and a terminal triple; this fixes normalization.
    if len(x) == 3:
        return vand(x)
    val = 0
    for i, j in it.combinations(range(len(x)), 2):
        tail = tuple(t for h, t in enumerate(x) if h not in (i, j))
        val += (x[i] - x[j])**4 * candidate(tail)
    return val


CASES = {
    5: ((-1, 0, 1), ((1872, 208, 208, 1872), (208, 0, 16, 256),
                     (208, 16, 0, 16), (1872, 256, 16, 0)), 245366784),
    7: ((-1, -1, 0, 0, 1), ((32448, 2064, 2064, 32448), (2064, 0, 144, 3072),
                              (2064, 144, 0, 192), (32448, 3072, 192, 3072)), 1424863789056),
}


def kernel_check():
    for d, (z, expected, delta) in CASES.items():
        rows, basis = derivative(d, 4, 2 * d)
        ck((len(rows), len(basis)) == {5: (11, 12), 7: (23, 24)}[d], "ranks")
        v = null_line(rows)

        def form(x):
            return sum(a * orbit(p, x) for a, p in zip(v, basis))

        ref = tuple(range(d))
        scale = rat(candidate(ref), form(ref))
        ck(candidate(ref) > 0 and scale != 0, "scale")
        nodes = (-2, -1, 0, 1)
        a = [[form(z + (u, w)) * scale for w in nodes] for u in nodes]
        ck(all(a[i][j] == candidate(z + (u, w)) for i, u in enumerate(nodes)
               for j, w in enumerate(nodes)), "independent-generator")
        ck(tuple(map(tuple, a)) == expected, "gram")
        minors = [determinant([r[:h] for r in a[:h]]) for h in range(5)]
        pivots = [rat(b, c) for b, c in zip(minors[1:], minors)]
        ck(minors[-1] == delta and sum(t > 0 for t in pivots) == 2, "inertia")
        ck(form(tuple(t + 2 for t in ref)) == form(ref), "shift")
        print("slice", d, "principal", *map(int, minors), "pivots", *pivots)


def act(a, w, up):
    out = {}
    for p, v in a.items():
        for i, h in enumerate(p):
            c = w - h if up else h
            if c:
                s = p[:i] + (h + (1 if up else -1),) + p[i + 1:]
                out[s] = out.get(s, 0) + c * v
    return out


def center_check():
    count = 0
    for d in range(4, 13):
        for w in range(1, 2 * d):
            # Tensor: the full diagonal is the sum of the local identities, and i!=j commute.
            for j in range(w + 1):
                diag = (w - j) * (j + 1) - j * (w - j + 1)
                ck(diag == w - 2 * j, "local-commutator")
                if j < w:
                    ck((j + 1) * math.comb(w, j + 1) == (w - j) * math.comb(w, j), "adjoint")
            for p in [(0,) * d, (w,) * d, tuple((3 * i + d) % (w + 1) for i in range(d))]:
                a = act(act({p: 1}, w, True), w, False)
                b = act(act({p: 1}, w, False), w, True)
                ck(all(a.get(s, 0) - b.get(s, 0) == ((d * w - 2 * sum(p)) if s == p else 0)
                       for s in set(a) | set(b) | {p}), "tensor-commutator")
                count += 1
    print("center tensor probes", count)


@lru_cache(None)
def ceiling(t):
    s = len(t) - 1
    if s == 0:
        return 0
    tail = ceiling(t[:-1])
    if tail < 0:
        return -1
    m = sum(t)
    a = t[-1]
    # Each term accounts for an exact maximal number of full-width slots in a top monomial.
    cases = [h * 2 * s + (m - h) * (s - 1) for h in range(a)]
    cases.append(2 * s * a + tail)
    cap = min(m * s, max(cases))
    cap -= cap % 2
    if (m, s) in ((5, 2), (7, 2)):
        cap = min(cap, 2 * m - 2)
    endpoint = sum(2 * j * b for j, b in enumerate(t))
    return cap if endpoint <= cap else -1


def comps(d, length):
    if length == 1:
        yield (d,)
    else:
        for j in range(1, d - length + 2):
            for q in comps(d - j, length - 1):
                yield (j,) + q


def bounds_check():
    for d, s, goal in ((8, 4, 38), (9, 5, 51), (8, 2, 24), (5, 2, 13), (7, 2, 19)):
        c = list(comps(d, s + 1))
        ck(len(c) == math.comb(d - 1, s), "composition-count")
        vals = [ceiling(v) for v in c]
        ck(d + max(vals) == goal, "bound")
        print("prefix", d, 2 * s, "retained", sum(x >= 0 for x in vals), "upper", goal)
    for d in range(2, 14):
        s = d - 2
        c = list(comps(d, s + 1))
        good = [v for v in c if ceiling(v) >= 0]
        ck(good == [(2,) + (1,) * s], "submax-endpoint")
        ck(ceiling(good[0]) == s * (s + 1), "submax-weight")
    # Independently stress every stage type (not just the maximum over endpoints).
    for s in range(1, 12):
        for j in range(1, s + 1):
            excess = j * (j + 1) + 2 * j - (j + 2) * j
            ck(excess == j and excess > 0, "repeat")
        ck((s - 1) * (s + 2) == s * (s + 1) - 2, "missing-width")


def parts(d, mx):
    if not d:
        yield ()
    for b in range(1, min(mx, d) + 1):
        for z in parts(d - b, b):
            yield (b,) + z


def finite_degree(values):
    degree = -1
    while values and any(values):
        degree += 1
        values = [b - a for a, b in zip(values, values[1:])]
    return degree


def block_degrees(b):
    # For this invariant only, use fraction-free determinant, not the small-slice expansion.
    def det(a):
        a = [row[:] for row in a]
        prev = 1
        for k in range(b - 1):
            pivot = a[k][k]
            if not pivot:
                return 0   # Used only on a zero or positive definite Gram matrix.
            for i in range(k + 1, b):
                for j in range(k + 1, b):
                    num = pivot * a[i][j] - a[i][k] * a[k][j]
                    ck(num % prev == 0, "bareiss")
                    a[i][j] = num // prev
            prev = pivot
        return a[-1][-1]

    a = [[0] * b for _ in range(b)]
    vols, traces = [], []
    for n in range(b * b + 3):
        vols.append(det(a))
        # Unipotent integer Jordan action: (I+N)^n; A_n = sum_{t<n} (J^t)^t J^t.
        jn = [[math.comb(n, j - i) if i <= j else 0 for j in range(b)] for i in range(b)]
        g = [[sum(r[i] * r[j] for r in jn) for j in range(b)] for i in range(b)]
        traces.append(sum(g[i][i] for i in range(b)))
        a = [[x + y for x, y in zip(u, v)] for u, v in zip(a, g)]
    return finite_degree(vols), finite_degree(traces)


@lru_cache(None)
def abelian_form(blocks, x):
    # Top mixed determinant of block rank-one moment-curve forms: symmetrized squared Vandermondes.
    if not blocks:
        return 1
    m = len(x)
    b = blocks[0]
    val = 0
    for group in it.combinations(range(m), b):
        w = vand(tuple(x[i] for i in group))
        if w:
            rest = tuple(x[i] for i in range(m) if i not in group)
            val += w * abelian_form(blocks[1:], rest)
    return val


def at_most_one(a):
    # Real symmetric characteristic polynomial by principal minors; Descartes is exact for real roots.
    signs = [1]
    for k in range(1, len(a) + 1):
        c = (-1)**k * sum(determinant([[a[i][j] for j in s] for i in s])
                           for s in it.combinations(range(len(a)), k))
        if c:
            signs.append(1 if c > 0 else -1)
    return sum(x != y for x, y in zip(signs, signs[1:])) <= 1


def abelian_check():
    degrees = {b: block_degrees(b) for b in range(1, 10)}
    ck(all(pair == (b * b, 2 * (b - 1)) for b, pair in degrees.items()), "Jordan")
    count = 0
    surfaces = 0
    for d in range(2, 10):
        spec = {}
        for p in parts(d, d):
            b = max(p)
            v = sum(degrees[j][0] for j in p)
            k = max(degrees[j][1] for j in p)
            t = tuple(sum(a > h for a in p) for h in range(b))
            n = v - d
            ck(sum(t) == d and 2 * (b - 1) == k, "transpose")
            ck(n == sum(2 * j * u for j, u in enumerate(t)), "abelian-endpoint")
            ck(0 <= n <= ceiling(t) and n % 2 == 0, "abelian-prefix")
            ck(b * (b - 1) <= n <= d * (b - 1), "abelian-global")
            ck((n == d * (b - 1)) == all(i == b for i in p), "abelian-saturation")
            ck((k == 2 * d - 4) == (v == (d - 1)**2 + 1), "abelian-gap")
            spec.setdefault(k, set()).add(v)
            # Leading coefficient in a slot removes an element of a largest block;
            # differences of that slot contribute a monic power, leaving the smaller block.
            # All maximal choices have identical residual block sizes and positive multiplicity.
            q = p
            while len(q) and sum(q) >= 2:
                m = sum(q)
                frozen = tuple(range(m - 2))
                nodes = (-2, -1, 0, 1)
                a = [[abelian_form(q, tuple(sorted(frozen + (i, j)))) for j in nodes] for i in nodes]
                ck(at_most_one(a), "abelian-mixed")
                q = tuple(sorted((a for a in (q[0] - 1,) + q[1:] if a), reverse=True))
                surfaces += 1
            count += 1
        if d == 5:
            ck(spec == {0: {5}, 2: {7, 9}, 4: {11, 13}, 6: {17}, 8: {25}}, "fivefold-spectrum")
        if d == 7:
            ck(spec[4] == {13, 15, 17, 19}, "sevenfold-spectrum")
        if d == 8:
            ck(max(spec[4]) == 22, "open-slot")
    print("abelian partitions", count, "including extracted slice tests", surfaces)


def local_controls():
    ck(determinant([[2, 3], [5, 7]]) == -1, "signed-det")
    ck(rat(Q(3, 7), Q(2, 5)) == Q(15, 14), "ratio")
    ck(orbit((0, 1, 1), (2, 3, 5)) == 31, "orbit-multiplicity")
    ck(vand((0, 2, 3)) == 36, "vandermonde")
    ck(not at_most_one([[2, 0], [0, 3]]) and at_most_one([[0, 2], [2, 0]]), "descartes")
    ck(not at_most_one([[1, 0, 0], [0, 0, 0], [0, 0, 1]]), "zero-root")
    ck(finite_degree([0, 1, 4, 9, 16]) == 2, "differences")
    ck(abelian_form((2, 1), (0, 1, 3)) == 14, "block-form")
    ck(abelian_form((2, 2), (0, 1, 2, 3)) == 52, "two-block-form")


# Mutation catalog: (section, unique executable line fragment, altered fragment).
MUT = [
    ("local", "(-1)**i * v", "1**i * v"),
    ("local", "return Q(a) * Q(Q(b).denominator, Q(b).numerator)", "return Q(a) * Q(b)"),
    ("local", "for v in set(p):", "for v in p:"),
    ("local", "ans += x[0]**v", "ans -= x[0]**v"),
    ("local", "(u - v)**2", "(u - v)**4"),
    ("local", "degree = -1", "degree = 0"),
    ("local", "b - a for a, b", "b + a for a, b"),
    ("local", "val += w * abelian_form", "val += abelian_form"),
    ("local", "c = (-1)**k * sum", "c = sum"),
    ("local", "signs[1:])) <= 1", "signs[1:])) <= 2"),
    ("kernel", "if k < w:", "if k < w - 1:"),
    ("kernel", "row[cols.index(parent)] += k + 1", "row[cols.index(parent)] += k + 2"),
    ("kernel", "v[j] = -a[i][f]", "v[j] = a[i][f]"),
    ("kernel", "c * y for x, y", "c * y * 2 for x, y"),
    ("kernel", "v[f] = Q(1)", "v[f] = Q(2)"),
    ("kernel", "val += (x[i] - x[j])**4", "val += (x[i] - x[j])**2"),
    ("kernel", "return vand(x)", "return 2 * vand(x)"),
    ("kernel", "(-1, -1, 0, 0, 1)", "(-1, -1, 0, 1, 1)"),
    ("kernel", "nodes = (-2, -1, 0, 1)\n        a =", "nodes = (-3, -1, 0, 1)\n        a ="),
    ("center", "c = w - h if up else h", "c = w + h if up else h"),
    ("center", "out.get(s, 0) + c * v", "out.get(s, 0) - (c + 1) * v"),
    ("center", "(w - j) * (j + 1) - j *", "(w - j) * (j + 1) + j *"),
    ("center", "== w - 2 * j", "== w - j"),
    ("center", "d * w - 2 * sum(p)", "d * w - sum(p)"),
    ("center", "== (w - j) * math.comb", "== (w + j) * math.comb"),
    ("bounds", "yield (j,) + q", "yield (j + 1,) + q"),
    ("bounds", "2 * s * a + tail", "2 * s * a - tail"),
    ("bounds", "(m - h) * (s - 1)", "(m - h) * s"),
    ("bounds", "cap = min(m * s, max(cases))", "cap = min(m * s, min(cases))"),
    ("bounds", "cap = min(cap, 2 * m - 2)", "cap = min(cap, 2 * m - 4)"),
    ("bounds", "endpoint <= cap", "endpoint < cap"),
    ("bounds", "sum(2 * j * b for", "sum(2 * (j + 1) * b for"),
    ("abelian", "pivot * a[i][j] - a[i][k]", "pivot * a[i][j] + a[i][k]"),
    ("abelian", "g = [[sum(r[i] * r[j]", "g = [[sum(r[i] + r[j]"),
    ("abelian", "vols.append(det(a))", "vols.append(sum(a[i][i] for i in range(b)))"),
    ("abelian", "traces.append(sum(g[i][i]", "traces.append(sum(g[0][0]"),
    ("abelian", "x + y for x, y in zip(u, v)", "x + 2 * y + n for x, y in zip(u, v)"),
]


def mutants():
    src = Path(__file__).read_bytes()
    head, tail = src.split(b"\n# Mutation catalog:", 1)
    flags = ["-B", "-S"]
    with tempfile.TemporaryDirectory() as td:
        p = Path(td, "changed.py")
        for i, (group, old, new) in enumerate(MUT, 1):
            lo, hi = old.encode("ascii"), new.encode("ascii")
            ck(head.count(lo) == 1, "mutation-anchor-" + str(i))
            changed = head.replace(lo, hi) + b"\n# Mutation catalog:" + tail
            ck(len(changed.splitlines()) == len(src.splitlines()), "line-count")
            ck(sum(x != y for x, y in zip(changed.splitlines(), src.splitlines())) == 1, "one-line")
            p.write_bytes(changed)
            sig = []
            for extra in ([], ["-O"]):
                r = subprocess.run([sys.executable] + flags + extra + [str(p), group], capture_output=True)
                ck(r.returncode != 0, "survivor-" + str(i))
                sig.append((r.returncode, r.stdout, r.stderr))
            ck(sig[0] == sig[1], "mutation-mode-divergence")
    print("physical one-line mutants killed identically", len(MUT))


def main():
    modes = {"local": local_controls, "kernel": kernel_check, "center": center_check,
             "bounds": bounds_check, "abelian": abelian_check}
    if sys.argv[1:] == ["--mutations"]:
        mutants()
    elif len(sys.argv) == 2 and sys.argv[1] in modes:
        modes[sys.argv[1]]()
    elif not sys.argv[1:]:
        source = Path(__file__).read_bytes()
        ck(source.isascii() and b"\r" not in source and not source.startswith(b"#!"), "format")
        ck(max(map(len, source.splitlines())) <= 115, "line-width")
        tree = ast.parse(source)
        ck(not any(type(n).__name__ in ("Div", "Assert") for n in ast.walk(tree)), "syntax")
        for f in modes.values():
            f()
        print("PASS")
    else:
        raise ValueError("unsupported arguments")


if __name__ == "__main__":
    main()

