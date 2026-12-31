"""Exact presentation quotients and their top pairings; no data files needed."""
import ast
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(test, label="check"):
    if not label:
        raise ValueError("FAIL: missing-label")
    if not test:
        raise ValueError("FAIL: " + str(label))


def audit_source():
    raw = Path(__file__).read_bytes()
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "ascii-lf")
    need(not raw.startswith(b"#!"), "no-shebang")
    need(max(map(len, raw.splitlines())) <= 115, "line-width")
    tree = ast.parse(raw, feature_version=(3, 9))
    bad_wt = "write" + "_text"
    bad_bc = "bit" + "_count"
    bad_fl = "fl" + "oat"
    for node in ast.walk(tree):
        need(not isinstance(node, (ast.Div, ast.Assert)), "no-div-or-assert")
        if isinstance(node, ast.Constant) and type(node.value).__name__ == bad_fl:
            need(False, "no-floats")
        if isinstance(node, ast.Name) and node.id in (bad_fl, bad_bc, bad_wt):
            need(False, "forbidden-name")
        if isinstance(node, ast.Attribute) and node.attr in (bad_bc, bad_wt):
            need(False, "forbidden-attr")


def addvec(x, y):
    return tuple(a + b for a, b in zip(x, y))


def minus(x):
    return tuple(-u for u in x)


class Field:
    def __init__(self, n):
        polys = {3: (1, 1), 6: (1, -1), 9: (1, 0, 0, 1, 0, 0), 12: (1, 0, -1, 0)}
        self.poly = polys[n]
        self.zero = (0,) * len(self.poly)
        self.one = (1,) + self.zero[1:]
        self.z = (0, 1) + self.zero[2:]
        self.pows = [self.one]
        for _ in range(1, n):
            self.pows.append(self.mul(self.pows[-1], self.z))
        need(self.mul(self.pows[-1], self.z) == self.one and len(set(self.pows)) == n, "primitive-roots")

    @lru_cache(None)
    def mul(self, a, b):
        n = len(a)
        v = [0] * (2 * n - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                v[i + j] += x * y
        for k in reversed(range(n, len(v))):
            for i, x in enumerate(self.poly):
                v[k - n + i] -= v[k] * x
        return tuple(v[:n])

    @lru_cache(None)
    def inv(self, a):
        for b in self.pows:
            if self.mul(a, b) == self.one:
                return b
            if self.mul(a, b) == minus(self.one):
                return minus(b)
        n = len(a)
        cols = [self.mul(a, tuple(int(i == k) for i in range(n))) for k in range(n)]
        mat = [list(r) + [int(i == 0)] for i, r in enumerate(zip(*cols))]
        for i in range(n):
            k = next((k for k in range(i, n) if mat[k][i]), None)
            need(k is not None, "field-inv-pivot")
            mat[i], mat[k] = mat[k], mat[i]
            need(mat[i][i] != 0, "field-inv-nonzero")
            mat[i] = [x * Fraction(1, mat[i][i]) for x in mat[i]]
            for k in range(n):
                if k != i:
                    c = mat[k][i]
                    mat[k] = [x - c * y for x, y in zip(mat[k], mat[i])]
        b = tuple(row[-1] for row in mat)
        need(self.mul(a, b) == self.one, "field-inv-check")
        return b

    def axpy(self, dst, row, scale):
        for j, x in row.items():
            y = addvec(dst.get(j, self.zero), self.mul(scale, x))
            if any(y):
                dst[j] = y
            else:
                dst.pop(j, None)


class Echelon:
    def __init__(self, f):
        self.f = f
        self.piv = {}

    def reduce(self, v):
        for p in sorted(self.piv):
            if p in v:
                self.f.axpy(v, self.piv[p], minus(v[p]))
        return v

    def insert(self, v):
        self.reduce(v)
        if v:
            p = min(v)
            s = self.f.inv(v[p])
            self.piv[p] = {j: self.f.mul(s, x) for j, x in v.items()}


def circle(j, d, h):
    return tuple((j + d * k) % 3 for k in range(h))


def gens(f, m):
    r = []
    for i in range(3):
        j = (i + 1) % 3
        r.append([((i, i), f.one)])
        r.append([((i, j, i), f.z), ((j, i, j), minus(f.one))])
    for sign in (1, -1):
        r.append([(circle(j, sign, 2 * m), f.pows[j * m]) for j in range(3)])
    return r


class Quot:
    def __init__(self, f, m):
        self.f = f
        self.words = [[()]]
        self.maps = [{}]
        rels = gens(f, m)
        for d in range(1, 4 * m + 2):
            old = self.words[-1]
            basis = [w + (i,) for w in old for i in range(3)]
            tab = Echelon(f)
            for rel in rels:
                t = d - len(rel[0][0])
                if t < 0:
                    continue
                for start in range(len(self.words[t])):
                    row = {}
                    for w, c in rel:
                        pre = self.eval(t, start, w[:-1])
                        branch = {3 * a + w[-1]: x for a, x in pre.items()}
                        f.axpy(row, branch, c)
                    tab.insert(row)
            free = [i for i in range(len(basis)) if i not in tab.piv]
            pos = {k: i for i, k in enumerate(free)}
            mp = {}
            for i in range(len(basis)):
                row = tab.reduce({i: f.one})
                mp[i] = {pos[k]: x for k, x in row.items()}
            self.maps.append(mp)
            self.words.append([basis[k] for k in free])

    @lru_cache(None)
    def eval(self, t, start, w):
        if not w:
            return {start: self.f.one}
        pre = self.eval(t, start, w[:-1])
        out = {}
        d = t + len(w)
        for j, c in pre.items():
            self.f.axpy(out, self.maps[d][3 * j + w[-1]], c)
        return out


def turn(a, b, j):
    return circle(j - a, 1, a + 1) + circle(j - 1, -1, b)


def shell(d):
    if d == 0:
        return [()]
    return [turn(a, d - 1 - a, j) for a in range(d) for j in range(3)]


@lru_cache(None)
def window(word):
    v = [0, 1, 2]
    z = 0
    for i in word:
        k = (i + 1) % 3
        c = 3 if k == 0 else 0
        u, w = v[i], v[k] + c
        if u >= w:
            return None
        z += i - u
        v[i], v[k] = w, u - c
    return tuple(v), z


def fold(h, a, b, j):
    d = a + b + 1
    if max(a, b) > h or d > 2 * h:
        return []
    if d == 2 * h:
        return [(-1, -1, -1)]
    if a == h:
        a, b, j = a - 1, b + 1, (j + 1) % 3
    elif b == h:
        a, b, j = a + 1, b - 1, (j + 1) % 3
    if d == h and min(a, b) == 0 and j == 0:
        return [(a, b, 1), (a, b, 2)]
    return [(a, b, j)]


def supports(h, d, dims):
    src = [(a, d - 1 - a, j) for a in range(d) for j in range(3)
           if max(a, d - 1 - a) < h and not (d == h and a in (0, d - 1) and j == 0)]
    detects = set()
    for n in (1, 2):
        t = d + n
        if t > 2 * h:
            continue
        shellmap = {}
        for a in range(t):
            for j in range(3):
                wh = window(turn(a, t - 1 - a, j))
                need(wh is not None, "supports-window")
                shellmap[wh[0]] = (a, t - 1 - a, j)
        for sign in (1, -1):
            for k in range(3):
                ctx = circle(k, sign, n)
                rows = {}
                for g in src:
                    w = turn(*g)
                    hit = window(ctx + w if sign == 1 else w + ctx)
                    if hit:
                        dest_key = shellmap.get(hit[0])
                        need(dest_key is not None, "supports-dest")
                        for dest in fold(h, *dest_key):
                            rows.setdefault(dest, []).append(g)
                detects.update(v[0] for v in rows.values() if len(v) == 1)
    need(len(detects) == dims[d], "supports-dim")


def check(m):
    h = 2 * m
    f = Field(3 * m)
    alg = Quot(f, m)
    dims = list(map(len, alg.words))
    expected = [1] + [3 * d for d in range(1, h)] + [3 * h - 2]
    need(dims == expected + expected[-2::-1] + [0], "hilbert-dims")
    need(sum(dims) == 12 * m * m, "total-dim")
    if m == 1:
        need(dims[2 * m + 1] == 3 and dims[4 * m + 1] == 0, "m1 degree-3 dim 3 and degree-5 vanishing")
    for d in range(1, 2 * h + 2):
        terms = shell(d)
        coords = [window(w) for w in terms]
        need(None not in coords and len({u for u, z in coords}) == 3 * d, "shell-growth")
        for w in terms:
            for i in range(3):
                j = (i + 1) % 3
                l, r = window(w + (i, j, i)), window(w + (j, i, j))
                need((l is None) == (r is None), "braid-survival")
                if l is not None:
                    need(l[0] == r[0] and l[1] + 1 == r[1], "braid-cocycle")
    for d in range(1, 2 * h):
        cand = [turn(a, d - 1 - a, j) for a in range(d) for j in range(3)
                if max(a, d - 1 - a) < h and not (d == h and j == 0 and a in (0, d - 1))]
        tab = Echelon(f)
        for w in cand:
            tab.insert(dict(alg.eval(0, 0, w)))
        need(len(cand) == len(tab.piv) == dims[d], "basis-indep")
    for d in range(1, 2 * h):
        supports(h, d, dims)
    for d in range(1, 2 * h + 2):
        for a in range(d):
            b = d - 1 - a
            for j in range(3):
                v = dict(alg.eval(0, 0, turn(a, b, j)))
                if max(a, b) > h:
                    need(not v, "fold-vanish")
                elif a == h:
                    f.axpy(v, alg.eval(0, 0, turn(a - 1, b + 1, j + 1)), f.pows[2 * m])
                    need(not v, "fold-vanish")
                elif b == h:
                    f.axpy(v, alg.eval(0, 0, turn(a + 1, b - 1, j + 1)), f.pows[2 * m])
                    need(not v, "fold-vanish")
    rels = gens(f, m)
    for sign, rel in zip((1, -1), rels[-2:]):
        for i in range(3):
            acc = {}
            for w, c in rel:
                k = (i + sign * m) % 3
                scale = f.pows[(-sign * m) % (3 * m)]
                for s, t in [(w + (i,), c), ((k,) + w, minus(f.mul(c, scale)))]:
                    hit = window(s)
                    if hit:
                        u, z = hit
                        f.axpy(acc, {u: f.pows[z % (3 * m)]}, t)
            need(not acc, "normality")
    top_ev = alg.eval(0, 0, turn(h, h - 1, 0))
    need(0 in top_ev, "top-eval-present")
    val = top_ev[0]
    for j in range(3):
        want = f.mul(val, f.pows[m * j])
        need(alg.eval(0, 0, turn(h, h - 1, j)) == {0: want}, "hex-P")
        need(alg.eval(0, 0, turn(h - 1, h, j)) == {0: minus(want)}, "hex-Q")
    mismatch = 0
    for d in range(2 * h + 1):
        e = 2 * h - d
        tab = Echelon(f)
        for i, a in enumerate(alg.words[d]):
            row = {}
            for j, b in enumerate(alg.words[e]):
                u = alg.eval(d, i, b).get(0, f.zero)
                v = alg.eval(e, j, a).get(0, f.zero)
                need(u == (minus(v) if d % 2 else v), "graded-sym")
                mismatch += int(u != v)
                if any(u):
                    row[j] = u
            tab.insert(row)
        need(len(tab.piv) == dims[d] == dims[e], "pairing-rank")
    need(mismatch > 0, "noncyclic-witness")
    print("m=%d dims=%s rank=full noncyclic_entries=%d" % (m, ",".join(map(str, dims)), mismatch))


def main():
    for m in (1, 2, 3, 4):
        check(m)


MUT = [
    ("6: (1, -1)", "6: (1, 1)"),
    ("9: (1, 0, 0, 1, 0, 0)", "9: (1, 0, 0, -1, 0, 0)"),
    ("12: (1, 0, -1, 0)", "12: (1, 0, 1, 0)"),
    ("self.z = (0, 1)", "self.z = (1, 0)"),
    ("v[k - n + i] -= v[k] * x", "v[k - n + i] += v[k] * x"),
    ("v[i + j] += x * y", "v[i + j] -= x * y"),
    ("r.append([((i, i), f.one)])", "r.append([((i, j), f.one)])"),
    ("((i, j, i), f.z)", "((i, j, i), f.one)"),
    ("((j, i, j), minus(f.one))", "((j, i, j), f.one)"),
    ("for sign in (1, -1):", "for sign in (1, 1):"),
    ("circle(j, sign, 2 * m)", "circle(j, sign, 2 * m + 1)"),
    ("f.pows[j * m]", "f.pows[0]"),
    ("j = (i + 1) % 3", "j = (i - 1) % 3"),
    ("3 * a + w[-1]", "3 * a + (w[-1] + 1) % 3"),
    ("circle(j - a, 1, a + 1)", "circle(j - a, -1, a + 1)"),
    ("circle(j - 1, -1, b)", "circle(j + 1, -1, b)"),
    ("k = (i + 1) % 3", "k = (i - 1) % 3"),
    ("c = 3 if k == 0 else 0", "c = 0 if k == 0 else 0"),
    ("if u >= w:", "if u <= w:"),
    ("z += i - u", "z += u - i"),
    ("v[i], v[k] = w, u - c", "v[i], v[k] = w, u + c"),
    ("(i + sign * m) % 3", "(i - sign * m) % 3"),
    ("(-sign * m) % (3 * m)", "(sign * m) % (3 * m)"),
    ("if max(a, d - 1 - a) < h", "if max(a, d - 1 - a) <= h"),
]


def flags():
    return (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)


def mutation():
    source = Path(__file__).read_bytes().decode("ascii")
    core, rest = source.split("MUT = [", 1)
    opts = (["-B"] if sys.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    if sys.flags.optimize:
        opts.append("-" + "O" * sys.flags.optimize)
    sig = ",".join(map(str, flags()))
    drv_src = (
        "import importlib.util, sys\n"
        "sys.stdout.reconfigure(encoding='utf-8', newline='\\n')\n"
        "sys.stderr.reconfigure(encoding='utf-8', newline='\\n')\n"
        "sp = importlib.util.spec_from_file_location('cand', sys.argv[1])\n"
        "m = importlib.util.module_from_spec(sp)\n"
        "sp.loader.exec_module(m)\n"
        "if sys.argv[2] != ','.join(map(str, m.flags())):\n"
        "    sys.exit(8)\n"
        "try:\n"
        "    m.main()\n"
        "except ValueError as err:\n"
        "    if str(err).startswith('FAIL: '):\n"
        "        print('ValueError: ' + str(err))\n"
        "        sys.exit(9)\n"
        "    raise\n"
        "print('PASS_BASE')\n"
    )
    with tempfile.TemporaryDirectory() as folder:
        p = Path(folder).joinpath("candidate.py")
        drv = Path(folder).joinpath("run_mut.py")
        drv.write_bytes(drv_src.encode("ascii"))
        args = [sys.executable] + opts + [str(drv), str(p), sig]
        p.write_bytes(source.encode("ascii"))
        base = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
        need(
            base.returncode == 0
            and base.stderr == b""
            and base.stdout.endswith(b"PASS_BASE\n"),
            "baseline-failed",
        )
        for k, (before, after) in enumerate(MUT):
            need(core.count(before) >= 1, "mut-anchor-" + str(k + 1))
            mutated = core.replace(before, after, 1) + "MUT = [" + rest
            need(
                sum(a != b for a, b in zip(source.splitlines(), mutated.splitlines())) == 1,
                "mut-single-line",
            )
            p.write_bytes(mutated.encode("ascii"))
            proc = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
            lines = proc.stdout.splitlines()
            ok = (
                proc.returncode == 9
                and proc.stderr == b""
                and bool(lines)
                and lines[-1].startswith(b"ValueError: FAIL: ")
            )
            need(ok, "survivor or nonmath failure at mutation " + str(k + 1))
    print("physical mathematical mutants=%d killed=%d" % (len(MUT), len(MUT)))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            audit_source()
            main()
            mutation()
        elif not sys.argv[1:]:
            audit_source()
            main()
        else:
            print("ERROR: unexpected CLI arguments", file=sys.stderr)
            sys.exit(2)
    except ValueError as err:
        if str(err).startswith("FAIL: "):
            print("ValueError: " + str(err))
            sys.exit(9)
        raise
