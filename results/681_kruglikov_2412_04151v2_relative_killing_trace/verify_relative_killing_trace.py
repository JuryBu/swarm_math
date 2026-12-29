"""Exact Taylor-polynomial prolongation in raw coordinate jets. Standard library only."""
import ast
import hashlib
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path


def check(x, label):
    if not x:
        raise ValueError(label)


@lru_cache(None)
def mono(m, k):
    if m == 1:
        return ((k,),)
    return tuple((i,) + b for i in range(k + 1) for b in mono(m - 1, k - i))


def change(b, i, v):
    return b[:i] + (b[i] + v,) + b[i + 1:]


def add(row, col, val):
    if val:
        t = row.get(col, 0) + val
        if t:
            row[col] = t
        else:
            row.pop(col, None)


def axpy(r, s, c):
    if c:
        for j, v in s.items():
            add(r, j, c * v)


def scale(r, c):
    return {j: v * c for j, v in r.items() if v * c}


def splitrow(r, n):
    return ({j: v for j, v in r.items() if j < n}, {j - n: v for j, v in r.items() if j >= n})


@lru_cache(None)
def symbol(m, d, k):
    # T = v dot d_z at one order k. Partition into independent multidegree blocks.
    cols = list(itertools.product(mono(m, k), mono(m, d)))
    targets = list(itertools.product(mono(m, k - 1), mono(m, d + 1)))
    idx = {pair: i for i, pair in enumerate(cols)}
    pivots = {}
    for h, (b, a) in enumerate(targets):
        lhs = {}
        for i in range(m):
            if a[i]:
                j = idx[change(b, i, 1), change(a, i, -1)]
                lhs[j] = b[i] + 1
        comb = {h: 1}
        while lhs:
            j = min(lhs)
            if j not in pivots:
                c = Q(1, lhs[j])
                pivots[j] = scale(lhs, c), scale(comb, c)
                break
            p, q = pivots[j]
            aij = -lhs[j]
            axpy(lhs, p, aij)
            axpy(comb, q, aij)
        else:
            raise ValueError("symbol not onto")
    free = tuple(i for i in range(len(cols)) if i not in pivots)
    return cols, targets, pivots, free


def coeff(m, d, a, r, kind):
    # Taylor coefficients of [2d v0 - |v|^2 partial_v0] phi' + L(v).
    # Each returns (value, derivative in the base x0) at 0; all other base derivatives vanish.
    c = (1, 2, 0)[r]
    dc = (2, 0, 0)[r]
    data = [(change(a, 0, 1), 2 * d * c, 2 * d * dc)]
    if a[0]:
        u = change(a, 0, -1)
        for j in range(m):
            data.append((change(u, j, 2), -a[0] * c, -a[0] * dc))
    if kind:
        lx = (2, 0, 0)[r]
        ly = (1, 3, 2)[r] if kind == 2 else (1, 0, 0)[r]
        dly = (3, 4, 0)[r] if kind == 2 else 0
        data.append((change(a, 0, 1), lx, 0))
        data.append((change(a, 1, 1), ly, dly))
        if m == 3:
            data.append((change(a, 2, 1), (-1, 0, 0)[r], 0))
    return data


def rank(m, d):
    return math.comb(m + d, d) * math.comb(m + d - 1, d) // (d + 1)


def build(m, d, kind):
    n = rank(m, d)
    names = [((0,) * m, a) for a in mono(m, d)]
    jets = {p: {i: 1} for i, p in enumerate(names)}
    sizes = [len(names)]
    for k in range(1, d + 2):
        cols, tar, piv, free = symbol(m, d, k)
        right = {pair: {} for pair in tar}
        for r in range(min(k, 3)):
            for b in mono(m, k - 1 - r):
                h = change(b, 0, r)
                for a in mono(m, d):
                    v = jets[b, a]
                    for t, c, dc in coeff(m, d, a, r, kind):
                        out = right[h, t]
                        axpy(out, v, c)
                        if dc:
                            for j, val in v.items():
                                if j < n:
                                    add(out, n + j, dc * val)
        levels = {}
        for i in free:
            levels[i] = {len(names): 1}
            names.append(cols[i])
        sizes.append(len(free))
        for i in sorted(piv, reverse=True):
            row, s = piv[i]
            v = {}
            for j, c in s.items():
                axpy(v, right[tar[j]], c)
            for j, c in row.items():
                if j != i:
                    axpy(v, levels[j], -c)
            levels[i] = v
        for i, pair in enumerate(cols):
            jets[pair] = levels[i]
        # A separate literal coefficient extraction verifies every equation including its first derivative.
        for b, a in tar:
            v = {}
            for i in range(m):
                if a[i]:
                    pair = change(b, i, 1), change(a, i, -1)
                    axpy(v, jets[pair], b[i] + 1)
            check(v == right[b, a], "PDE residual")
    check(len(names) == n and sizes[-1] == 0, "finite type rank")
    matrices = []
    tangents = []
    for i in range(m):
        mat, der = [], []
        for b, a in names:
            v, dv = splitrow(jets[change(b, i, 1), a], n)
            # D_i = partial_i + A_i for the equation D_i u = 0.
            mat.append(scale(v, -1 - b[i]))
            der.append(scale(dv, -1 - b[i]))
        matrices.append(mat)
        tangents.append(der)
    return matrices, tangents, sizes


def product(a, b):
    rows = []
    for row in a:
        r = {}
        for j, val in row.items():
            axpy(r, b[j], val)
        rows.append(r)
    return rows


def trace(a):
    return sum(row.get(i, 0) for i, row in enumerate(a))


def curvature(mats, ders, i, j):
    ab = product(mats[i], mats[j])
    ba = product(mats[j], mats[i])
    for h, row in enumerate(ab):
        axpy(row, ba[h], -1)
        if i == 0:
            axpy(row, ders[j][h], 1)
        if j == 0:
            axpy(row, ders[i][h], -1)
    return ab


def feed(digest, mat):
    for row in mat:
        s = ';'.join('%d:%s' % (j, row[j]) for j in sorted(row))
        digest.update((s + '|').encode('ascii'))


# Regression fingerprints supplement (never replace) the PDE residuals and independent trace oracles.
FIXED = {
    (2, 1): "fe491d7281da8569ca0889b8d464c4fe14d7cf4b3c781c6ec79adb684c92067d",
    (2, 2): "577a9d30f1c391edf3a04a2f1631258ec31e7016404b2d691f1a73a911c34254",
    (2, 3): "803f4adf84151e8238d82e4651d8f0617b37c66dfc51b582cab3dac87bc9bbcf",
    (2, 4): "c0a604aff06ba768261dc1f14746291f9b9e88e0f8aebd1ed01b5773cd3787a7",
    (3, 1): "ec6f46e9b10c73b155b633c724cd13809390a2c1ff5dcbb6f2f8619f214fbe77",
    (3, 2): "f1032d38ee54f1262ba20c7827cefa5db24438d7cafc667e1481f487007c8b59",
    (3, 3): "eaed7cd3c1476ac3635a6e1b63a4a38d641e96004ac90c86fed1cdf3c58f380b",
    (3, 4): "7562afccbcec312b02000a714ce12cac62f19b3f0ca3f1fb736bdbc8f0b3133b",
}


def instance(m, d):
    n = rank(m, d)
    digest = hashlib.sha256()
    traces = []
    for kind in (0, 1, 2):
        mats, ders, sizes = build(m, d, kind)
        weights = sum((d + k) * r for k, r in enumerate(sizes))
        l0 = [2, 1, -1] if kind else [0, 0, 0]
        for i in range(m):
            feed(digest, mats[i])
            feed(digest, ders[i])
            check(trace(mats[i]) == -weights * int(i == 0) - n * l0[i], "determinant connection")
        vals = []
        for i, j in itertools.combinations(range(m), 2):
            f = curvature(mats, ders, i, j)
            feed(digest, f)
            target = -3 * n if kind == 2 and (i, j) == (0, 1) else 0
            check(trace(f) == target, "curvature trace")
            vals.append(trace(f))
        traces.append(vals)
    key = digest.hexdigest()
    if FIXED:
        check(key == FIXED[m, d], "full matrix regression")
    return n, traces[-1], key


def geometry(m):
    # These coefficients are independent coordinate calculations, not obtained from the jet trace.
    def gamma(h, i, j):
        return int(h == i and j == 0) + int(h == j and i == 0) - int(i == j and h == 0)

    def form(i, j):
        return 3 * (int((i, j) == (0, 1)) - int((i, j) == (1, 0)))

    # R^0_{1 0 1}: the quadratic products cancel for this plane.
    sec = 2 * gamma(0, 1, 1)
    for h in range(m):
        sec += gamma(0, 0, h) * gamma(h, 1, 1) - gamma(0, 1, h) * gamma(h, 0, 1)
    cod = -4
    for i, h in itertools.product(range(m), repeat=2):
        cod += gamma(h, i, i) * form(h, 1) + gamma(h, i, 1) * form(i, h)
    check(sec == -2 and cod == {2: 2, 3: -1}[m], "curved and noncoclosed sample")


def main():
    for m in (2, 3):
        geometry(m)
        for d in (1, 2, 3, 4):
            n, tr, h = instance(m, d)
            print("m=%d d=%d rank=%d curvature=%s matrices=%s" % (m, d, n, tr, h))


def mutations():
    # Change numerical mathematics in the original source, then run each changed file in a fresh interpreter.
    subs = (
        ("lhs[j] = b[i] + 1", "lhs[j] = b[i] + 2"),
        ("comb = {h: 1}", "comb = {h: -1}"),
        ("axpy(comb, q, aij)", "axpy(comb, q, 2 * aij)"),
        ("c = (1, 2, 0)[r]", "c = (1, 3, 0)[r]"),
        ("dc = (2, 0, 0)[r]", "dc = (1, 0, 0)[r]"),
        ("2 * d * c, 2 * d * dc", "d * c, 2 * d * dc"),
        ("-a[0] * c, -a[0] * dc", "a[0] * c, -a[0] * dc"),
        ("lx = (2, 0, 0)[r]", "lx = (3, 0, 0)[r]"),
        ("ly = (1, 3, 2)[r]", "ly = (1, 3, 5)[r]"),
        ("dly = (3, 4, 0)[r]", "dly = (3, 8, 0)[r]"),
        ("(-1, 0, 0)[r], 0", "(-2, 0, 0)[r], 0"),
        ("range(min(k, 3))", "range(min(k, 2))"),
        ("add(out, n + j, dc * val)", "add(out, n + j, -dc * val)"),
        ("axpy(v, right[tar[j]], c)", "axpy(v, right[tar[j]], 2 * c)"),
        ("axpy(v, levels[j], -c)", "axpy(v, levels[j], c)"),
        ("mat.append(scale(v, -1 - b[i]))", "mat.append(scale(v, -1 + b[i]))"),
        ("der.append(scale(dv, -1 - b[i]))", "der.append(scale(dv, 1 + b[i]))"),
        ("axpy(r, b[j], val)", "axpy(r, b[j], -val)"),
        ("axpy(row, ba[h], -1)", "axpy(row, ba[h], 1)"),
        ("axpy(row, ders[j][h], 1)", "axpy(row, ders[j][h], -1)"),
        ("sec = 2 * gamma(0, 1, 1)", "sec = 3 * gamma(0, 1, 1)"),
        ("cod = -4", "cod = -3"),
        ("int(i == j and h == 0)", "int(i == j and h == 1)"),
        ("return 3 * (int((i, j)", "return 2 * (int((i, j)"),
    )
    path = Path(__file__)
    src = path.read_bytes().decode("ascii")
    before, sep, after = src.partition("\ndef mutations():")
    check(sep and len(subs) >= 20, "mutation design")
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    check(sys.flags.dont_write_bytecode and sys.flags.no_site and sys.flags.optimize in (0, 1), "parent flags")
    with tempfile.TemporaryDirectory(prefix="jet-mutants-") as tmp:
        for n, (a, b) in enumerate(subs, 1):
            check(before.count(a) == 1 and a != b, "unique mathematical edit " + str(n))
            new = before.replace(a, b) + sep + after
            count = sum(x != y for x, y in zip(src.splitlines(), new.splitlines()))
            check(count == 1 and len(src.splitlines()) == len(new.splitlines()), "exactly one line")
            ast.parse(new)
            f = Path(tmp, "m%02d.py" % n)
            f.write_bytes(new.encode("ascii"))
            run = subprocess.run([sys.executable] + flags + [str(f), "--child", str(sys.flags.optimize)],
                                 capture_output=True, timeout=45)
            if run.returncode != 23 or run.stderr or not run.stdout.startswith(b"FLAGS_OK\nREJECT "):
                raise RuntimeError("mutation %d not rejected correctly: %r %r" % (n, run.stdout, run.stderr))
    print("24/24 single-line mathematical mutants rejected after child flag verification")


if __name__ == "__main__":
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:2] == ["--child"]:
        f = sys.flags
        check(f.dont_write_bytecode == f.no_site == 1 and f.optimize == int(sys.argv[2]), "child mode")
        print("FLAGS_OK")
        try:
            for mm in (2, 3):
                geometry(mm)
                for dd in (1, 2, 3, 4):
                    instance(mm, dd)
        except ValueError as exc:
            print("REJECT " + str(exc))
            sys.exit(23)
    elif sys.argv[1:] == ["--mutate"]:
        mutations()
    else:
        check(not sys.argv[1:], "unknown option")
        main()
