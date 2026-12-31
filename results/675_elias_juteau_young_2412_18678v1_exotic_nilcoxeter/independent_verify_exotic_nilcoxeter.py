"""An exact calculation in a two-sided quotient of twisted affine word space."""
import ast
import functools
import itertools
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction

cache = functools.lru_cache(None)
Z = ()
O = (1,)
N = (-1,)
I = (0, 1, 2)


def need(test, name):
    if not name:
        raise ValueError("FAIL: missing-label")
    if not test:
        raise ValueError("FAIL: " + str(name))


def audit_source():
    raw = pathlib.Path(__file__).read_bytes()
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


def trim(v):
    v = list(v)
    while v and not v[-1]:
        v.pop()
    return tuple(v)


@cache
def plus(a, b):
    return trim(x + y for x, y in itertools.zip_longest(a, b, fillvalue=0))


@cache
def minus(a):
    return tuple(-x for x in a)


class Field:
    def __init__(self, m):
        # Low coefficient first; the monic leading coefficient is implicit.
        self.f = {
            1: (1, 1),
            2: (1, -1),
            3: (1, 0, 0, 1, 0, 0),
            4: (1, 0, -1, 0),
        }[m]
        self.order = 3 * m
        self.p = [O]
        for _ in range(self.order):
            self.p.append(self.mul(self.p[-1], (0, 1)))
        need(self.p.pop() == O and len(set(self.p)) == self.order, "primitive")
        need(plus(O, plus(self.p[m], self.p[2 * m])) == Z, "cube-root")

    def root(self, k):
        return self.p[k % self.order]

    @cache
    def mul(self, a, b):
        if not a or not b:
            return Z
        if a == O:
            return b
        if b == O:
            return a
        v = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                v[i + j] += x * y
        n = len(self.f)
        while len(v) > n:
            lead = v.pop()
            for i, x in enumerate(self.f):
                v[len(v) - n + i] -= lead * x
        return trim(v)

    @cache
    def inv(self, a):
        need(bool(a), "nonzero-pivot")
        if a in self.p:
            return self.root(-self.p.index(a))
        # Linear equations for multiplication by a in the standard power basis.
        n = len(self.f)
        cols = [self.mul(a, (0,) * k + O) for k in range(n)]
        rows = [[c[i] if i < len(c) else 0 for c in cols] + [int(i == 0)] for i in range(n)]
        for j in range(n):
            piv = next((i for i in range(j, n) if rows[i][j]), None)
            need(piv is not None, "field-pivot")
            rows[piv], rows[j] = rows[j], rows[piv]
            s = Fraction(1, rows[j][j])
            rows[j] = [x * s for x in rows[j]]
            for i in range(n):
                if i != j:
                    v = rows[i][j]
                    rows[i] = [x - v * y for x, y in zip(rows[i], rows[j])]
        result = trim(r[-1] for r in rows)
        need(self.mul(a, result) == O, "inverse")
        return result


def put(row, k, c):
    z = plus(row.get(k, Z), c)
    if z:
        row[k] = z
    else:
        row.pop(k, None)


class Linear:
    def __init__(self, f):
        self.rows = {}
        self.f = f

    def reduce(self, row):
        row = dict(row)
        for j in sorted(self.rows):
            if j in row:
                c = minus(row[j])
                for k, v in self.rows[j].items():
                    put(row, k, self.f.mul(c, v))
        return row

    def add(self, row):
        row = self.reduce(row)
        if row:
            j = min(row)
            s = self.f.inv(row[j])
            self.rows[j] = {k: self.f.mul(s, z) for k, z in row.items()}
            need(self.rows[j][j] == O, "monic")


@cache
def step(w, i):
    j = (i + 1) % 3
    wrap = 3 if j == 0 else 0
    hi = w[j] + wrap
    if w[i] >= hi:
        return None
    v = list(w)
    v[i], v[j] = hi, w[i] - wrap
    # Independent cocycle: use the *upper neighbor*, not the lower entry.
    return tuple(v), i + 1 - hi  # @up


@cache
def read(w, word):
    exp = 0
    for i in word:
        pair = step(w, i)
        if pair is None:
            return None
        w, t = pair
        exp += t
    return w, exp


def cyc(j, sign, n):
    return tuple((j + sign * t) % 3 for t in range(n))  # @walk


def turn(a, b, j):
    return cyc(j - a, 1, a + 1) + cyc(j - 1, -1, b)


class Calc:
    def __init__(self, m):
        self.m = m
        self.f = Field(m)
        self.h = 2 * m
        self.top = 4 * m
        self.words = {I: ()}
        self.shell = [[I]]
        for d in range(1, self.top + 2):
            new = []
            for w in self.shell[-1]:
                for i in I:
                    p = step(w, i)
                    if p and p[0] not in self.words:
                        v = p[0]
                        new.append(v)
                        self.words[v] = self.words[w] + (i,)
            need(len(new) == 3 * d, "affine-growth")
            self.shell.append(new)
        self.gens = [self.literal((i,))[0] for i in I]
        self.ideal = [Linear(self.f) for _ in self.shell]
        self.free = []
        self.pos = {}
        self.deg = {}
        for d, ws in enumerate(self.shell):
            for w in ws:
                self.deg[w] = d
        self.check_braids()
        self.build()

    def check_braids(self):
        for ws in self.shell:
            for w in ws:
                for i in I:
                    j = (i + 1) % 3
                    need(read(w, (i, i)) is None, "square")
                    l = read(w, (i, j, i))
                    r = read(w, (j, i, j))
                    need((l is None) == (r is None), "braid-survival")
                    if l:
                        need(l[0] == r[0] and l[1] + 1 == r[1], "braid-cocycle")

    def literal(self, word):
        p = read(I, word)
        need(p is not None, "reduced-literal")
        return p[0], self.f.root(p[1])

    @cache
    def mono(self, u, v):
        p = read(u, self.words[v])
        if p is None:
            return None
        base_p = read(I, self.words[v])
        need(base_p is not None, "mono-base-read")
        a = base_p[1]
        return p[0], self.f.root(p[1] - a)  # @basis

    def times(self, row, i, side):
        gen = self.gens[i]
        out = {}
        for w, c in row.items():
            p = self.mono(gen, w) if side == 0 else self.mono(w, gen)
            if p:
                put(out, p[0], self.f.mul(c, p[1]))
        return out

    def build(self):
        for sg in (1, -1):
            row = {}
            for j in I:
                w, c = self.literal(cyc(j, sg, self.h))
                weight = self.f.root(self.m * j)  # @weight
                put(row, w, self.f.mul(c, weight))
            need(len(row) == 3, "three-terms")
            for i in I:
                rhs = self.times(row, (i + sg * self.m) % 3, 0)  # @rotation
                s = self.f.root(-sg * self.m)  # @normal
                rhs = {w: self.f.mul(s, c) for w, c in rhs.items()}
                need(rhs == self.times(row, i, 1), "normality")
            self.ideal[self.h].add(row)
        for d, ws in enumerate(self.shell):
            eq = self.ideal[d]
            free = [w for w in ws if w not in eq.rows]  # @complement
            self.free.append(free)
            expected = sum(int(a + b + c == d) for a in range(self.h) for b in range(self.h) for c in I)
            need(len(free) == expected, "Hilbert")
            if d + 1 < len(self.shell):
                # Induction: all two-sided translates, not just L*N or N*S.
                for row in eq.rows.values():
                    for i in I:
                        for side in (0, 1):
                            self.ideal[d + 1].add(self.times(row, i, side))  # @propagate
        self.all = [w for ws in self.free for w in ws]
        self.pos = {w: i for i, w in enumerate(self.all)}
        need(len(self.all) == 12 * self.m * self.m, "dimension")
        need(len(self.free[-2]) == 1 and not self.free[-1], "cutoff")
        self.peak = self.free[-2][0]

    @cache
    def coord(self, w):
        return self.ideal[self.deg[w]].reduce({w: O})

    @cache
    def product(self, u, v):
        if self.deg[u] + self.deg[v] > self.top:
            return {}
        p = self.mono(u, v)
        if p is None:
            return {}
        w, c = p
        return {k: self.f.mul(c, x) for k, x in self.coord(w).items()}

    def in_quot(self, word):
        w, c = self.literal(word)
        return {k: self.f.mul(c, v) for k, v in self.coord(w).items()}

    def pairing(self):
        peak = self.peak
        f = self.f
        # Normalize on the literal P_0; this is independent of the BFS free label.
        t = self.f.inv(self.in_quot(turn(self.h, self.h - 1, 0)).get(peak, Z))
        for j in I:
            val = f.root(j * self.m)  # @pval
            p = self.in_quot(turn(self.h, self.h - 1, j))
            q = self.in_quot(turn(self.h - 1, self.h, j))
            need(f.mul(p.get(peak, Z), t) == val, "hex-P")
            need(f.mul(q.get(peak, Z), t) == minus(val), "hex-Q")
        mat = Linear(f)
        comm = [Linear(f) for _ in self.shell]
        for u in self.all:
            row = {}
            for v in self.all:
                uv = self.product(u, v)
                vu = self.product(v, u)
                c = f.mul(t, uv.get(peak, Z))  # @entry
                if c:
                    row[self.pos[v]] = c
                if u in self.gens:
                    need(plus(c, f.mul(t, vu.get(peak, Z))) == Z, "anti-trace")
                d = self.deg[u] + self.deg[v]
                if d <= self.top:
                    dif = dict(uv)
                    for w, a in vu.items():
                        put(dif, w, minus(a))  # @comm
                    comm[d].add(dif)
            need(all(self.deg[u] + self.deg[self.all[j]] == self.top for j in row), "pairing-support")
            mat.add(row)
        n = len(self.all)
        rank = len(mat.rows)
        need(rank == n, "full-pairing")
        need(not comm[self.top].reduce({peak: O}), "top-trace-obstruction")
        # Entire (possibly inhomogeneous) dual: variables for *every* quotient basis element.
        # Commutator constraints separate by homogeneous degree; compute nullities of all blocks.
        null = [len(ws) - len(eq.rows) for ws, eq in zip(self.free, comm)]
        need(null[0] == 1 and null[1] == 3 and null[self.top] == 0, "symmetric-dual")
        return rank, null[:-1]

    def small_support(self):
        # Change BFS quotient coordinates to literal manuscript labels ONLY for this auxiliary test.
        # A lifted basis row has its tag after all pivot columns. Its negative remainder
        # when reducing a quotient vector gives the coefficients in the chosen word basis.
        labels = [[] for _ in self.shell]
        labels[0] = [()]
        for a, b, j in itertools.product(range(self.h), range(self.h), I):
            if a + b + 1 == self.h and j == 0 and min(a, b) == 0:
                continue
            labels[a + b + 1].append(turn(a, b, j))
        labels[self.top].append(turn(self.h, self.h - 1, 0))
        bases = [Linear(self.f) for _ in self.shell]
        for d, words in enumerate(labels):
            for n, word in enumerate(words):
                r = {self.pos[w]: x for w, x in self.in_quot(word).items()}
                r[len(self.all) + n] = O
                bases[d].add(r)
            need(len(words) == len(self.free[d]), "small-basis")
            need(all(j < len(self.all) for j in bases[d].rows), "small-independence")
        detected = []
        for d in range(1, self.top):
            seen = set()
            for ell, k, sg in itertools.product((1, 2), I, (1, -1)):
                if d + ell > self.top:
                    continue
                groups = {}
                y = cyc(k, sg, ell)
                for n, w in enumerate(labels[d]):
                    path = y + w if sg == 1 else w + y
                    p = read(I, path)
                    if p is None:
                        continue
                    q = {self.pos[v]: x for v, x in self.coord(p[0]).items()}
                    for col in bases[d + ell].reduce(q):
                        groups.setdefault(col, []).append(n)
                for indices in groups.values():
                    if len(indices) == 1:
                        seen.update(indices)
            detected.append(len(seen))
        need(detected == [len(x) for x in self.free[1:self.top]], "singleton")
        return detected


def run():
    for m in range(1, 5):
        a = Calc(m)
        rank, null = a.pairing()
        small = a.small_support() if m < 3 else []
        print("m=%d dim=%d rank=%d" % (m, len(a.all), rank))
        print(" quotient:", *map(len, a.free))
        print(" symmetric dual:", *null)
        if small:
            print(" singleton tests:", *small)


def mutations():
    # Change the computation itself on disk, not an in-memory switch or the output.
    # The selected line must be unique in the source portion preceding this function.
    return [
        ("i + 1 - hi  # @up", "hi - i - 1  # @up"),
        ("3 if j == 0 else 0", "6 if j == 0 else 0"),
        ("j + sign * t", "j - sign * t"),
        ("self.h = 2 * m", "self.h = 2 * m + 1"),
        ("self.top = 4 * m", "self.top = 4 * m - 1"),
        ("self.order = 3 * m", "self.order = 3 * m + 1"),
        ("1: (1, 1),", "1: (-1, 1),"),
        ("2: (1, -1),", "2: (1, 1),"),
        ("3: (1, 0, 0, 1, 0, 0)", "3: (1, 0, 0, -1, 0, 0)"),
        ("4: (1, 0, -1, 0)", "4: (1, 0, 1, 0)"),
        ("-= lead * x", "+= lead * x"),
        ("p[1] - a)  # @basis", "p[1] + a)  # @basis"),
        ("self.m * j)  # @weight", "-self.m * j)  # @weight"),
        ("i + sg * self.m", "i - sg * self.m"),
        ("-sg * self.m)  # @normal", "sg * self.m)  # @normal"),
        ("if w not in eq.rows", "if w in eq.rows"),
        ("self.ideal[self.h].add(row)", "self.ideal[self.h + 1].add(row)"),
        ("for sg in (1, -1):", "for sg in (1, 1):"),
        ("a + b + c == d", "a + b + c + 1 == d"),
        ("self.ideal[d + 1].add(self.times(row, i, side))", "self.ideal[d + 1].add({})"),
        ("f.root(j * self.m)  # @pval", "f.root(-j * self.m)  # @pval"),
        ("uv.get(peak, Z))  # @entry", "vu.get(peak, Z))  # @entry"),
        ("put(dif, w, minus(a))", "put(dif, w, a)"),
        ("self.h, self.h - 1, 0)).get", "self.h - 1, self.h, 0)).get"),
        ("row[self.pos[v]] = c", "row[self.pos[u]] = c"),
        ("p = self.in_quot(turn(self.h, self.h - 1, j))", "p = self.in_quot(turn(self.h - 1, self.h, j))"),
        ("if len(indices) == 1:", "if len(indices) == 0:"),
        ("labels[a + b + 1].append", "labels[a + b].append"),
        ("return self.root(-self.p.index(a))", "return self.root(self.p.index(a))"),
    ]


def mutate():
    source = pathlib.Path(__file__).read_bytes()
    head, tail = source.split(b"\ndef mutations():", 1)
    with tempfile.TemporaryDirectory() as td:
        seen = set()
        for j, (old, new) in enumerate(mutations(), 1):
            old, new = old.encode(), new.encode()
            need(head.count(old) == 1 and new != old, "unique-site-" + str(j))
            body = head.replace(old, new) + b"\ndef mutations():" + tail
            need(body not in seen, "distinct-source")
            seen.add(body)
            path = pathlib.Path(td).joinpath("mut_%02d.py" % j)
            path.write_bytes(body)
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            p = subprocess.run(args + [str(path)], capture_output=True, check=False)
            lines_out = p.stdout.splitlines()
            ok = (p.returncode == 37 and not p.stderr
                  and bool(lines_out) and lines_out[-1].startswith(b"ValueError: FAIL: "))
            need(ok, "escaped-" + str(j))
            msg = p.stdout.decode("ascii").split("FAIL: ")[-1].strip()
            print("mutant %02d rejected: %s" % (j, msg))
    print("physical mutants rejected:", len(seen))


if __name__ == "__main__":
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    try:
        if sys.argv[1:] == ["--mutate"]:
            audit_source()
            mutate()
        elif len(sys.argv) == 1:
            audit_source()
            run()
        else:
            need(False, "arguments")
    except ValueError as e:
        if not str(e).startswith("FAIL: "):
            raise
        print("ValueError: " + str(e))
        sys.exit(37)
